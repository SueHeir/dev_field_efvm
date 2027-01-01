//! `WallFluxCache` reports the flux that `viscous_system` applies at an isothermal and at a
//! radiative wall, bit for bit.

use std::sync::Arc;

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{
    boundary_system, BoundaryCondition, BoundaryRegistry, IsothermalWall, Periodic,
    RadiativeEquilibriumWall, Symmetry,
};
use field_efvm_diag::wall_flux::{extract_boundary_wall_flux, WallFluxCache};
use field_efvm_eos::{
    Eos, EosResource, IdealGas, Prandtl, SutherlandParams, ThermallyPerfectGas, TransportModel,
    Viscosity,
};
use field_efvm_solver::{IntegratorPlugin, SolverConfig, SolverPlugin};
use field_efvm_state::{CfdState, PrimVar, SolidWallThermal, WallFaceTemperatures};
use grass_app::prelude::*;
use grass_scheduler::Res;

const TW: f64 = 300.0;
const SIDES: [(BoundarySide, usize, usize); 2] =
    [(BoundarySide::XLo, 0, 1), (BoundarySide::XHi, 5, 4)];

/// Overwrite the wall ghosts of the second row after the boundary step.
fn symmetry_in_second_row(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>, eos: Res<EosResource>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    for (side, ghost, cell) in SIDES {
        let interior = state.u[mesh.idx_raw(cell, 2, 1)];
        state.u[mesh.idx_raw(ghost, 2, 1)] = Symmetry.ghost(&interior, side, &*eos.0);
    }
}

/// Four cells of unequal width between the two walls, hottest at the first wall.
fn check(
    eos: Arc<dyn Eos>,
    ideal: Option<IdealGas>,
    visc: Viscosity,
    own: Option<TransportModel>,
    t: f64,
) {
    for real_step in [false, true] {
        run(&eos, ideal, visc, own, t, real_step);
    }
}

/// With `real_step` three stages of a Runge-Kutta scheme, which change state and ghosts after
/// the last flux. Otherwise a step so small that the state stays as the flux saw it.
fn run(
    eos: &Arc<dyn Eos>,
    ideal: Option<IdealGas>,
    visc: Viscosity,
    own: Option<TransportModel>,
    t: f64,
    real_step: bool,
) {
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 4,
            ny: 2,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.5, 0.2, 0.1],
            x_edges: Some(vec![0.0, 0.1, 0.3, 0.45, 0.5]),
            y_edges: None,
            z_edges: None,
        },
    });
    app.add_resource(EosResource(eos.clone()));
    if let Some(gas) = ideal {
        app.add_resource(gas);
    }
    if let Some(model) = own {
        app.add_resource(model);
    }
    app.add_resource(visc);
    app.add_resource(WallFaceTemperatures::default());
    field_core::register_field_data!(&mut app, CfdState::default());
    app.add_update_system(boundary_system::<UniformMesh>, MeshScheduleSet::Boundary);
    app.add_update_system(symmetry_in_second_row, MeshScheduleSet::PreFlux);
    if real_step {
        IntegratorPlugin::rk3().build(&mut app);
    } else {
        IntegratorPlugin::euler().build(&mut app);
    }
    SolverPlugin::<UniformMesh>::new(SolverConfig {
        fixed_dt: Some(if real_step { 1e-7 } else { 1e-30 }),
        viscous: true,
        ..Default::default()
    })
    .build(&mut app);
    app.add_resource(
        BoundaryRegistry::default()
            .with_axis(1, Periodic)
            .with_axis(2, Periodic)
            .with(BoundarySide::XLo, IsothermalWall::moving(TW, [0.0, 7.0, 0.0]))
            .with(BoundarySide::XHi, RadiativeEquilibriumWall::new(0.8)),
    );
    app.prepare();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for i in 0..6 {
            let ti = t * (1.0 - 0.02 * i as f64);
            let u = eos.prim_to_cons(&PrimVar::new(
                1.0,
                0.0,
                2.0 + i as f64,
                0.0,
                eos.r_gas() * ti,
                ti,
            ));
            for j in 0..4 {
                for k in 0..3 {
                    state.u[mesh.idx_raw(i, j, k)] = u;
                }
            }
        }
    }
    for _ in 0..if real_step { 3 } else { 1 } {
        app.run();
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let walls = app.get_resource_ref::<WallFaceTemperatures>().unwrap();
    let model = own.unwrap_or(TransportModel::from_resources(visc, Prandtl::AIR));
    let cache = |u: &[_], walls| WallFluxCache::with_transport(&*mesh, u, None, &**eos, model, walls);
    let name = format!("cp={} {visc:?} own={} T={t} real_step={real_step}", eos.cp(t), own.is_some());

    let applied = cache(&state.u, Some(&walls));
    if !real_step {
        for j in 0..2 {
            let column = applied.normal_column(&*mesh, 0, j, 0, None, SolidWallThermal::Adiabatic);
            for i in 0..4 {
                let rhs = state.rhs[mesh.idx(i, j, 0)];
                let (heat, shear) = (column.energy_divergence[i], column.stress_divergence[i][1]);
                assert_eq!(rhs.rho_e.to_bits(), heat.to_bits(), "{name} cell {i} {j}");
                assert_eq!(rhs.rho_v.to_bits(), shear.to_bits(), "{name} cell {i} {j}");
            }
        }
    }

    let from_ghost = cache(&state.u, None);
    for (side, ghost, cell) in SIDES {
        let heat = applied.boundary_face(&*mesh, side, 0, 0).heat_into_wall();
        assert!(heat > 0.0, "{name} {side:?}");
        // The definition of the flux, with the temperature of the first cell as it is now.
        let (first, last) = (mesh.idx_raw(cell, 1, 1), mesh.idx_raw(ghost, 1, 1));
        let tw = walls.applied().find(|(face, _)| *face == (first, last)).expect("a wall").1;
        let t1 = eos.temperature(&state.u[first]);
        let k = |t, cp| model.eval(t, cp).1;
        let k_face = 0.5 * (k(t1, eos.cp_state(&state.u[first])) + k(tw, eos.cp(tw)));
        let expected = k_face * (t1 - tw) / (0.5 * mesh.spacing(0, cell - 1));
        assert!((heat / expected - 1.0).abs() < 1e-11, "{name} {side:?}: {heat}, not {expected}");
        if side == BoundarySide::XLo {
            assert_eq!(tw, TW);
        }
        // The ghost overwritten after the boundary step decides in the second row.
        let open = applied.boundary_face(&*mesh, side, 1, 0).heat_into_wall();
        assert!(open.abs() < 1e-3 * heat, "{name} {side:?}: {open} against {heat}");
        if own.is_none() {
            let profile = extract_boundary_wall_flux(
                &*mesh, &state.u, None, &**eos, &visc, Prandtl::AIR, Some(&walls), side,
            );
            assert_eq!(profile.heat_into_wall, [heat, open], "{name} {side:?}");
        }
        // The case must be one in which the limited ghost gives a different flux.
        if t > 2000.0 {
            // The stages have changed the ghost, so its state no longer identifies the wall.
            assert_eq!(walls.get(first, last, &state.u[last]).is_none(), real_step, "{name}");
            let old = from_ghost.boundary_face(&*mesh, side, 0, 0).heat_into_wall();
            assert!(old < 0.8 * heat, "{name} {side:?}: {old} against {heat}");
        }
    }
}

#[test]
fn wall_flux_matches_solver() {
    let gas = IdealGas::air();
    let white = TransportModel::sutherland(SutherlandParams::AIR_WHITE, Prandtl(0.71));
    for t in [330.0, 900.0, 3000.0] {
        for visc in [Viscosity::Constant(1e-5), Viscosity::Sutherland] {
            check(Arc::new(gas), Some(gas), visc, None, t);
            check(Arc::new(gas), None, visc, None, t);
            check(Arc::new(ThermallyPerfectGas::air()), None, visc, None, t);
        }
        check(Arc::new(gas), Some(gas), Viscosity::Sutherland, Some(white), t);
    }
}
