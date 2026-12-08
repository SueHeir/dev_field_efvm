//! Self-contained blowing-wall mass and energy balance verification tests for
//! `field_efvm_ibm`'s generalized [`FieldValuedBlowingIbmPlugin`],
//! [`SurfaceThermalBlowingField`], [`BlowingSurfaceCells`], and
//! [`compute_cfd_mass_balance`].

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow, Symmetry};
use field_efvm_eos::{
    solve_radiative_equilibrium_temperature, thermal_conductivity_pr, Eos, IdealGas, Prandtl,
    Viscosity,
};
use field_efvm_ibm::{
    build_blowing_surface_cells, compute_blowing_source_totals, compute_cfd_mass_balance,
    BlowingSurfaceCells, FieldValuedBlowingIbmPlugin, IbmGhostCells, IbmGhostInfo,
    MassBalanceConfig, SurfaceBlowingPatch, SurfaceThermalBlowingField, SurfaceThermalBlowingState,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;

/// Helper: populate a planar immersed solid (`y < y_wall`) with ghost cells and
/// [`BlowingSurfaceCells`] on `app`.
fn install_planar_immersed_wall<P>(
    app: &mut App,
    y_wall: f64,
    init_fluid: ConsVar,
    init_solid: ConsVar,
    mut patch_classifier: P,
) -> f64
where
    P: FnMut([f64; 3], [f64; 3]) -> Option<u32>,
{
    let mut ghosts = IbmGhostCells::default();
    let (blow_cells, local_area) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let [ni, nj, nk] = mesh.dims();
        let ng = mesh.n_ghost();

        for k in 0..nk + 2 * ng {
            for j in 0..nj + 2 * ng {
                for i in 0..ni + 2 * ng {
                    let c = mesh.idx_raw(i, j, k);
                    let cc = mesh.cell_centroid(c);
                    let is_solid = cc[1] < y_wall;
                    mask.solid[c] = is_solid;
                    state.u[c] = if is_solid { init_solid } else { init_fluid };
                    state.rhs[c] = ConsVar::ZERO;
                }
            }
        }

        // Solid cells immediately below y_wall become IBM ghost cells
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    if !mask.solid[c] {
                        continue;
                    }
                    let c_up = mesh.idx_raw(i + ng, j + ng + 1, k + ng);
                    if mask.solid[c_up] {
                        continue;
                    }
                    let cc = mesh.cell_centroid(c);
                    let dist = y_wall - cc[1];
                    let sp = [cc[0], y_wall, cc[2]];
                    let bid = patch_classifier(sp, [0.0, 1.0, 0.0]).unwrap_or(0);
                    ghosts.cells.push((
                        c,
                        IbmGhostInfo {
                            cell_center: cc,
                            image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                            normal: [0.0, 1.0, 0.0],
                            body_id: bid,
                            wall_velocity: [0.0; 3],
                        },
                    ));
                }
            }
        }

        build_blowing_surface_cells(
            &*mesh,
            &mask,
            |p| (p[1] - y_wall, [0.0, 1.0, 0.0]),
            patch_classifier,
        )
    };

    app.add_resource(ghosts);
    app.add_resource(blow_cells);
    local_area
}

/// Closed-cavity transient mass and energy conservation test:
///
/// An inviscid, quiescent ideal gas sits inside a closed `SlipWall` box above an
/// immersed solid wall (`y < 0.25`) that injects gas at constant mass flux
/// `mdot_w` and prescribed enthalpy `h_blow`. Because all outer walls are
/// impermeable slip walls and the immersed wall is adiabatic (zero conductive
/// heat flux, symmetric density/pressure mirror so HLLC wall flux vanishes),
/// the global fluid mass and total energy must increase by the exact time
/// integral of the blowing mass and energy sources.
#[test]
fn blowing_wall_closed_cavity_transient_mass_and_energy_conservation() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let p0 = 101_325.0;
    let t0 = 300.0;
    let rho0 = p0 / (gas.r_gas * t0);
    let u_init = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t0));

    let y_wall = 0.25;
    let cfg = UniformMeshConfig {
        nx: 6,
        ny: 8,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let mdot_w = 0.2; // kg/(m^2 s)
    let h_inj = gas.enthalpy(450.0);
    let patch = SurfaceBlowingPatch::from_nodes(
        0,
        vec![field_efvm_ibm::SurfacePatchNode::new(
            [0.5, y_wall, 0.125],
            [0.0, 1.0, 0.0],
            0.25,
            SurfaceThermalBlowingState::blowing_with_enthalpy(t0, mdot_w, h_inj),
        )],
    );
    let field = SurfaceThermalBlowingField::from_patches(vec![patch], t0);

    let walls = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SlipWall)
        .with(BoundarySide::XHi, SlipWall)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with(BoundarySide::ZLo, Symmetry)
        .with(BoundarySide::ZHi, Symmetry);

    // Use adiabatic wall thermal so the immersed wall has zero conductive flux
    // and symmetric ghost density/pressure under HLLC.
    let mut plugin = FieldValuedBlowingIbmPlugin::with_field(field.clone());
    plugin.initial_thermal = SolidWallThermal::Adiabatic;

    let solver_cfg = SolverConfig {
        cfl: 0.3,
        ..SolverConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        .add_plugins(plugin);
    app.prepare();

    let blow_area = install_planar_immersed_wall(&mut app, y_wall, u_init, u_init, |_, _| Some(0));
    assert!((blow_area - 0.25).abs() < 1e-12);

    let comm = CommResource(Box::new(grass_mpi::SingleProcessComm::new()));
    let bal0 = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("state");
        let mask = reg.expect::<SolidMask>("mask");
        let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
        let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
        let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
        compute_cfd_mass_balance(
            &*mesh,
            &state,
            &mask,
            &gas,
            &field_res,
            &bc,
            Some(&*th),
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::full_domain(),
        )
    };

    let n_steps = 40;
    let mut expected_dm = 0.0_f64;
    let mut expected_de = 0.0_f64;

    for _ in 0..n_steps {
        // Compute pre-step blowing source rate (exact for forward Euler)
        let pre_tot = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("state");
            let mask = reg.expect::<SolidMask>("mask");
            let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
            let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
            let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
            compute_blowing_source_totals(
                &state,
                &mask,
                &gas,
                &field_res,
                &bc,
                Some(&*th),
                None,
                None,
                Prandtl::AIR,
            )
        };
        app.run();
        let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
        expected_dm += dt * pre_tot.mdot_kgs;
        expected_de += dt * pre_tot.edot_w;
    }

    let bal1 = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("state");
        let mask = reg.expect::<SolidMask>("mask");
        let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
        let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
        let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
        compute_cfd_mass_balance(
            &*mesh,
            &state,
            &mask,
            &gas,
            &field_res,
            &bc,
            Some(&*th),
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::full_domain(),
        )
    };

    let actual_dm = bal1.m_fluid_kg - bal0.m_fluid_kg;
    let actual_de = bal1.e_fluid_j - bal0.e_fluid_j;

    // Non-vacuity: measurable mass and energy were actually injected
    assert!(
        expected_dm > 1e-6,
        "expected measurable mass injection, got {expected_dm:.3e}"
    );
    assert!(
        actual_dm > 1e-6 && actual_de > 1.0,
        "fluid mass/energy must increase: dm={actual_dm:.3e}, de={actual_de:.3e}"
    );

    let mass_rel_err = (actual_dm - expected_dm).abs() / expected_dm;
    let energy_rel_err = (actual_de - expected_de).abs() / expected_de;
    assert!(
        mass_rel_err < 1e-10,
        "closed-cavity blowing mass balance failed: actual_dm={actual_dm:.10e}, expected_dm={expected_dm:.10e}, rel_err={mass_rel_err:.3e}"
    );
    assert!(
        energy_rel_err < 1e-10,
        "closed-cavity blowing energy balance failed: actual_de={actual_de:.10e}, expected_de={expected_de:.10e}, rel_err={energy_rel_err:.3e}"
    );
}

/// Open supersonic channel steady-state mass & energy balance verification:
///
/// Supersonic M = 2.0 flow enters at `XLo`, passes over an immersed floor
/// (`y < 0.25`) carrying two surface-mesh patches:
/// - Patch 0 (`0.25 <= x <= 1.25`): triangulated blowing patch with spatially
///   varying `T_w(x)` and `mdot_blow(x)`.
/// - Patch 1 (`x < 0.25 || x > 1.25`): non-blowing isothermal patch.
///
/// Advances to steady state with [`FieldValuedBlowingIbmPlugin`] + HLLC + RK3
/// and verifies via [`compute_cfd_mass_balance`] that:
/// - `mdot_out > mdot_in` (blowing strictly adds mass to the outflow),
/// - global steady-state mass balance `|mdot_out - (mdot_in + mdot_blow)| / (mdot_in + mdot_blow) < 2%`,
/// - global steady-state energy balance `|edot_out - (edot_in + edot_blow)| / (edot_in + edot_blow) < 2%`.
#[test]
fn blowing_wall_supersonic_channel_steady_mass_and_energy_balance() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let p_inf = 10_000.0;
    let t_inf = 300.0;
    let rho_inf = p_inf / (gas.r_gas * t_inf);
    let a_inf = (gas.gamma * gas.r_gas * t_inf).sqrt();
    let u_inf = 2.0 * a_inf;
    let prim_inf = PrimVar::new(rho_inf, u_inf, 0.0, 0.0, p_inf, t_inf);
    let cons_inf = gas.prim_to_cons(&prim_inf);
    let cons_stag = gas.prim_to_cons(&PrimVar::new(rho_inf, 0.0, 0.0, 0.0, p_inf, t_inf));

    let y_wall = 0.25;
    let cfg = UniformMeshConfig {
        nx: 16,
        ny: 8,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [2.0, 1.0, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // Triangulated blowing surface-mesh patch on x in [0.25, 1.25], y = y_wall, z in [0, 0.25]
    let verts = [
        [0.25, y_wall, 0.0],
        [1.25, y_wall, 0.0],
        [1.25, y_wall, 0.25],
        [0.25, y_wall, 0.25],
    ];
    let tris = [[0, 1, 2], [0, 2, 3]];
    let blowing_patch =
        SurfaceBlowingPatch::from_triangle_mesh(0, &verts, &tris, |_idx, c, _n, _a| {
            let tw = 320.0 + 40.0 * (c[0] - 0.25);
            SurfaceThermalBlowingState::blowing(tw, 2.0)
        });
    let non_blowing_patch = SurfaceBlowingPatch::uniform(1, t_inf, 0.0).with_blowing_enabled(false);
    let field = SurfaceThermalBlowingField::from_patches(
        vec![blowing_patch, non_blowing_patch],
        t_inf,
    );

    let walls = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: prim_inf.rho,
                u: prim_inf.u,
                v: prim_inf.v,
                w: prim_inf.w,
                p: prim_inf.p,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with(BoundarySide::ZLo, Symmetry)
        .with(BoundarySide::ZHi, Symmetry);

    let plugin = FieldValuedBlowingIbmPlugin::with_field(field).with_first_order_mirror(200.0);
    let solver_cfg = SolverConfig {
        cfl: 0.4,
        ..SolverConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| cons_inf))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        .add_plugins(plugin);
    app.prepare();

    let _area = install_planar_immersed_wall(&mut app, y_wall, cons_inf, cons_stag, |sp, _| {
        if sp[0] >= 0.25 && sp[0] <= 1.25 {
            Some(0)
        } else {
            Some(1)
        }
    });

    // Advance 250 RK3 steps (750 substeps) to reach steady supersonic flow
    for _ in 0..750 {
        app.run();
    }

    let comm = CommResource(Box::new(grass_mpi::SingleProcessComm::new()));
    let bal = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("state");
        let mask = reg.expect::<SolidMask>("mask");
        let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
        let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
        let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
        compute_cfd_mass_balance(
            &*mesh,
            &state,
            &mask,
            &gas,
            &field_res,
            &bc,
            Some(&*th),
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::full_domain(),
        )
    };

    // Exact injected mass rate on patch 0: mdot = 2.0 * (1.0 m * 0.25 m) = 0.5 kg/s
    assert!(
        (bal.mdot_blow_src_kgs - 0.5).abs() < 1e-12,
        "expected mdot_blow_src=0.5, got {}",
        bal.mdot_blow_src_kgs
    );
    assert!(
        bal.mdot_out_kgs > bal.mdot_in_kgs + 0.4,
        "outflow ({:.4}) must exceed inflow ({:.4}) by blowing rate ({:.4})",
        bal.mdot_out_kgs,
        bal.mdot_in_kgs,
        bal.mdot_blow_src_kgs
    );
    assert!(
        bal.rel_steady_err < 0.02,
        "steady-state mass balance residual too large: {:.4e} (in={:.4}, blow={:.4}, out={:.4})",
        bal.rel_steady_err,
        bal.mdot_in_kgs,
        bal.mdot_blow_src_kgs,
        bal.mdot_out_kgs
    );
    assert!(
        bal.rel_energy_steady_err < 0.02,
        "steady-state energy balance residual too large: {:.4e} (e_in={:.4e}, e_blow={:.4e}, e_out={:.4e})",
        bal.rel_energy_steady_err,
        bal.edot_in_w,
        bal.edot_blow_src_w,
        bal.edot_out_w
    );
}

/// Radiative-equilibrium wall + blowing unification end-to-end test:
///
/// Verifies that `FieldValuedBlowingIbmPlugin::radiative_equilibrium` runs
/// inside a full solver loop, preserves `SolidWallThermal::RadiativeEquilibrium`,
/// solves the local convective–radiative balance at every solid ghost cell,
/// and reports consistent blowing mass and energy injection rates.
#[test]
fn blowing_wall_radiative_equilibrium_coupled_solve() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(0.05);
    let pr = Prandtl::AIR;
    let eps = 0.85;
    let t_amb = 300.0;

    let p0 = 50_000.0;
    let t_fluid = 1600.0;
    let rho0 = p0 / (gas.r_gas * t_fluid);
    let prim_init = PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_fluid);
    let cons_init = gas.prim_to_cons(&prim_init);

    let y_wall = 0.5;
    let cfg = UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let blow_field = SurfaceThermalBlowingField::uniform(300.0, 0.05);
    let plugin = FieldValuedBlowingIbmPlugin::radiative_equilibrium(eps)
        .with_ambient(t_amb)
        .with_blowing_field(blow_field);

    let walls = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SlipWall)
        .with(BoundarySide::XHi, SlipWall)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with(BoundarySide::ZLo, Symmetry)
        .with(BoundarySide::ZHi, Symmetry);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| cons_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            ..SolverConfig::default()
        }))
        .add_plugins(plugin);
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let _area = install_planar_immersed_wall(&mut app, y_wall, cons_init, cons_init, |_, _| Some(0));

    for _ in 0..5 {
        app.run();
    }

    let comm = CommResource(Box::new(grass_mpi::SingleProcessComm::new()));
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("state");
    let mask = reg.expect::<SolidMask>("mask");
    let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
    let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
    let th = app.get_resource_ref::<SolidWallThermal>().unwrap();

    assert!(matches!(
        *th,
        SolidWallThermal::RadiativeEquilibrium { .. }
    ));

    // Check ghost cell wall temperature lies in (t_amb, t_fluid) and matches radiative eq
    let c_solid = mesh.idx(1, 1, 0);
    let c_fluid = mesh.idx(1, 2, 0);
    let t_s = gas.cons_to_prim(&state.u[c_solid]).t;
    let t_f = gas.cons_to_prim(&state.u[c_fluid]).t;
    let t_w = 0.5 * (t_s + t_f);
    assert!(
        t_w > t_amb && t_w < t_f,
        "radiative-equilibrium wall temperature must lie in ({t_amb}, {t_f}), got {t_w}"
    );
    let dn_wall = 0.5 * 0.25;
    let k = thermal_conductivity_pr(visc.mu(t_f), gas.gamma, gas.r_gas, pr);
    let tw_expected = solve_radiative_equilibrium_temperature(t_f, k, dn_wall, eps, t_amb);
    // Tolerance allows one explicit step of fluid temperature drift since PreFlux
    assert!(
        (t_w - tw_expected).abs() / tw_expected < 1e-2,
        "t_w={t_w:.2} vs expected {tw_expected:.2}"
    );

    let bal = compute_cfd_mass_balance(
        &*mesh,
        &state,
        &mask,
        &gas,
        &field_res,
        &bc,
        Some(&*th),
        None,
        Some(visc),
        pr,
        &comm,
        MassBalanceConfig::full_domain(),
    );
    let tot = compute_blowing_source_totals(
        &state,
        &mask,
        &gas,
        &field_res,
        &bc,
        Some(&*th),
        None,
        Some(visc),
        pr,
    );
    assert!((bal.mdot_blow_src_kgs - tot.mdot_kgs).abs() < 1e-14);
    assert!((bal.edot_blow_src_w - tot.edot_w).abs() < 1e-10);
    assert!(bal.mdot_blow_src_kgs > 0.0 && bal.edot_blow_src_w > 0.0);
}
