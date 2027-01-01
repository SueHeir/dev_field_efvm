//! Unit tests for `field_efvm_diag::wall_flux` against analytical steady conduction
//! and compressible Couette profiles, stretched grids, all six `BoundarySide`
//! orientations, `field_efvm_solver::assemble_viscous_pr` consistency, and IBM
//! fluid↔solid faces.
//!
//! Pure unit tests: no `App`, no `FieldDefaultPlugins`, no MPI.

use field_efvm_boundary::{BoundaryCondition, IsothermalWall, SlipWall};
use field_efvm_diag::wall_flux::{
    extract_boundary_wall_flux, extract_wall_normal_column, WallFluxCache,
};
use field_efvm_eos::{
    thermal_conductivity_cp, thermal_conductivity_pr, Eos, EquilibriumAir, IdealGas, Prandtl,
    ThermallyPerfectGas, Viscosity,
};
use field_efvm_solver::assemble_viscous_pr;
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use field_core::{BoundarySide, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const PR: f64 = 0.71;
const P0: f64 = 101_325.0;

fn air_gas() -> IdealGas {
    IdealGas {
        gamma: GAMMA,
        r_gas: R_GAS,
    }
}

/// Fill all 6 ghost slabs of `u` using per-side `BoundaryCondition::ghost`
/// (mirroring layer `g` from interior layer `g`, identical to
/// `field_efvm_boundary::boundary_system`).
fn fill_ghosts(
    mesh: &UniformMesh,
    u: &mut [ConsVar],
    eos: &dyn Eos,
    bcs: [&dyn BoundaryCondition; 6],
) {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();

    // XLo / XHi
    for k in 0..nk {
        for j in 0..nj {
            for g in 0..ng {
                let c_int = mesh.idx_raw(ng + g, j + ng, k + ng);
                let c_gh = mesh.idx_raw(ng - 1 - g, j + ng, k + ng);
                u[c_gh] = bcs[0].ghost(&u[c_int], BoundarySide::XLo, eos);

                let c_int_hi = mesh.idx_raw(ng + ni - 1 - g, j + ng, k + ng);
                let c_gh_hi = mesh.idx_raw(ng + ni + g, j + ng, k + ng);
                u[c_gh_hi] = bcs[1].ghost(&u[c_int_hi], BoundarySide::XHi, eos);
            }
        }
    }
    // YLo / YHi
    for k in 0..nk {
        for i in 0..ni {
            for g in 0..ng {
                let c_int = mesh.idx_raw(i + ng, ng + g, k + ng);
                let c_gh = mesh.idx_raw(i + ng, ng - 1 - g, k + ng);
                u[c_gh] = bcs[2].ghost(&u[c_int], BoundarySide::YLo, eos);

                let c_int_hi = mesh.idx_raw(i + ng, ng + nj - 1 - g, k + ng);
                let c_gh_hi = mesh.idx_raw(i + ng, ng + nj + g, k + ng);
                u[c_gh_hi] = bcs[3].ghost(&u[c_int_hi], BoundarySide::YHi, eos);
            }
        }
    }
    // ZLo / ZHi
    for j in 0..nj {
        for i in 0..ni {
            for g in 0..ng {
                let c_int = mesh.idx_raw(i + ng, j + ng, ng + g);
                let c_gh = mesh.idx_raw(i + ng, j + ng, ng - 1 - g);
                u[c_gh] = bcs[4].ghost(&u[c_int], BoundarySide::ZLo, eos);

                let c_int_hi = mesh.idx_raw(i + ng, j + ng, ng + nk - 1 - g);
                let c_gh_hi = mesh.idx_raw(i + ng, j + ng, ng + nk + g);
                u[c_gh_hi] = bcs[5].ghost(&u[c_int_hi], BoundarySide::ZHi, eos);
            }
        }
    }
}

fn geometric_edges(n: usize, length: f64, ratio: f64) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            let s = i as f64 / n as f64;
            length * (ratio.powf(s) - 1.0) / (ratio - 1.0)
        })
        .collect()
}

/// Steady 1-D Fourier conduction across a uniform channel (`T_0 = 300 K`,
/// `T_1 = 400 K`, `H = 1 m`, `Pr = 0.71`).
///
/// Exact Fourier heat flux `q_y = -k (T_1 - T_0) / H` is recovered to machine
/// precision on both `YLo` and `YHi`, shear stress is identically zero, and
/// integrated heat into the two walls sums to zero.
#[test]
fn conduction_uniform_channel_exact_heat_flux_and_zero_shear() {
    let gas = air_gas();
    let mu = 1.0;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);

    let h = 1.0;
    let t0 = 300.0;
    let t1 = 400.0;
    let q_exact = -k_exact * (t1 - t0) / h;

    let (nx, ny, nz, ng) = (4, 16, 2, 2);
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.5, h, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, k);
                let y = mesh.cell_centroid(c)[1];
                let t = t0 + (t1 - t0) * (y / h);
                let rho = P0 / (R_GAS * t);
                u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
            }
        }
    }

    let wall_lo = IsothermalWall::stationary(t0);
    let wall_hi = IsothermalWall::stationary(t1);
    fill_ghosts(
        &mesh,
        &mut u,
        &gas,
        [&SlipWall, &SlipWall, &wall_lo, &wall_hi, &SlipWall, &SlipWall],
    );

    let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr, None);
    let prof_lo = cache.boundary_profile(&mesh, BoundarySide::YLo);
    let prof_hi = cache.boundary_profile(&mesh, BoundarySide::YHi);

    assert_eq!(prof_lo.len(), nx * nz);
    assert_eq!(prof_hi.len(), nx * nz);
    assert!((prof_lo.total_area() - 0.5 * 0.25).abs() < 1e-14);
    assert!((prof_hi.total_area() - 0.5 * 0.25).abs() < 1e-14);

    // T_1 > T_0 => heat flows in -y (from YHi into YLo).
    // On YLo: heat_axis = q_exact < 0, heat_into_wall = -q_exact > 0.
    // On YHi: heat_axis = q_exact < 0, heat_into_wall = +q_exact < 0.
    for t1_idx in 0..nz {
        for t0_idx in 0..nx {
            let s_lo = prof_lo.sample(t0_idx, t1_idx);
            let s_hi = prof_hi.sample(t0_idx, t1_idx);
            assert!(
                (s_lo.heat_axis() / q_exact - 1.0).abs() < 1e-12,
                "YLo heat_axis mismatch: got {}, exact {q_exact}",
                s_lo.heat_axis()
            );
            assert!(
                (s_hi.heat_axis() / q_exact - 1.0).abs() < 1e-12,
                "YHi heat_axis mismatch: got {}, exact {q_exact}",
                s_hi.heat_axis()
            );
            assert!(s_lo.heat_into_wall() > 0.0);
            assert!(s_hi.heat_into_wall() < 0.0);
            assert!((s_lo.heat_into_wall() - (-q_exact)).abs() / q_exact.abs() < 1e-12);
            assert!((s_hi.heat_into_wall() - q_exact).abs() / q_exact.abs() < 1e-12);
            assert!((s_lo.heat_into_fluid() + s_lo.heat_into_wall()).abs() < 1e-12);
            // Stationary wall (u = 0): total viscous energy entering wall equals conductive heat.
            assert!(
                (s_lo.energy_into_wall() - s_lo.heat_into_wall()).abs() < 1e-12 * q_exact.abs(),
                "YLo stationary energy_into_wall ({}) != heat_into_wall ({})",
                s_lo.energy_into_wall(),
                s_lo.heat_into_wall()
            );
            assert!(
                (s_hi.energy_into_wall() - s_hi.heat_into_wall()).abs() < 1e-12 * q_exact.abs(),
                "YHi stationary energy_into_wall ({}) != heat_into_wall ({})",
                s_hi.energy_into_wall(),
                s_hi.heat_into_wall()
            );
            assert!(
                (s_lo.energy_into_wall() + s_hi.energy_into_wall()).abs() < 1e-11 * q_exact.abs()
            );
            assert!(s_lo.shear_magnitude() < 1e-14);
            assert!(s_hi.shear_magnitude() < 1e-14);
            assert!(s_lo.position[1].abs() < 1e-14);
            assert!((s_hi.position[1] - h).abs() < 1e-14);
        }
    }

    // Global steady heat balance: heat leaving YHi equals heat entering YLo.
    let net_q = prof_lo.integrated_heat_into_wall() + prof_hi.integrated_heat_into_wall();
    assert!(
        net_q.abs() < 1e-11 * q_exact.abs() * prof_lo.total_area(),
        "global conduction energy balance failed: net_q = {net_q}"
    );
    assert!(prof_lo.mean_shear_magnitude() < 1e-14);

    // One-shot wrapper must match the cached profile bit-for-bit.
    let oneshot = extract_boundary_wall_flux(&mesh, &u, None, &gas, &visc, pr, None, BoundarySide::YLo);
    assert_eq!(oneshot, prof_lo);
}

/// Steady 1-D conduction on a geometrically stretched mesh (`r = 20`, matching
/// `bench_wall_heatflux`'s flat-plate wall clustering).
#[test]
fn conduction_stretched_mesh_exact_heat_flux() {
    let gas = air_gas();
    let mu = 1.0;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);

    let h = 0.16;
    let t0 = 315.0;
    let t1 = 300.0;
    let q_exact = -k_exact * (t1 - t0) / h; // positive (+y, wall heats fluid)

    let (nx, ny, nz, ng) = (3, 20, 1, 2);
    let y_edges = geometric_edges(ny, h, 20.0);
    let dy_wall = y_edges[1] - y_edges[0];
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, h, 0.1],
        x_edges: None,
        y_edges: Some(y_edges.clone()),
        z_edges: None,
    });

    let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];
    for j in 0..ny {
        for i in 0..nx {
            let c = mesh.idx(i, j, 0);
            let y = mesh.cell_centroid(c)[1];
            let t = t0 + (t1 - t0) * (y / h);
            let rho = P0 / (R_GAS * t);
            u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
        }
    }

    let wall_lo = IsothermalWall::stationary(t0);
    let wall_hi = IsothermalWall::stationary(t1);
    fill_ghosts(
        &mesh,
        &mut u,
        &gas,
        [&SlipWall, &SlipWall, &wall_lo, &wall_hi, &SlipWall, &SlipWall],
    );

    let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr, None);
    let s_lo = cache.boundary_face(&mesh, BoundarySide::YLo, 1, 0);
    let s_hi = cache.boundary_face(&mesh, BoundarySide::YHi, 1, 0);

    assert!(
        (s_lo.spacing_normal - dy_wall).abs() < 1e-14,
        "expected normal spacing {dy_wall}, got {}",
        s_lo.spacing_normal
    );
    assert!((s_lo.heat_axis() / q_exact - 1.0).abs() < 1e-12);
    assert!((s_hi.heat_axis() / q_exact - 1.0).abs() < 1e-12);
    // Lower wall is hotter than upper wall => heat enters fluid at YLo.
    assert!(s_lo.heat_into_fluid() > 0.0);
    assert!(s_hi.heat_into_wall() > 0.0);
    assert!((s_lo.energy_into_wall() - s_lo.heat_into_wall()).abs() < 1e-12 * q_exact.abs());
    assert!((s_hi.energy_into_wall() - s_hi.heat_into_wall()).abs() < 1e-12 * q_exact.abs());

    // Normal column face_coords must match the exact stretched mesh edges on
    // every interior and boundary face (not cell-centre midpoints).
    let col = cache.normal_column(&mesh, 1, 1, 0, None, SolidWallThermal::Adiabatic);
    assert_eq!(col.face_coords.len(), ny + 1);
    for (f, (&got, &expected)) in col.face_coords.iter().zip(y_edges.iter()).enumerate() {
        assert!(
            (got - expected).abs() < 1e-14,
            "stretched face_coords[{f}] mismatch: got {got}, expected {expected}"
        );
    }
}

/// Analytical compressible Couette flow with viscous heating (White, *Viscous
/// Fluid Flow*, 3rd ed., Sec. 3-2.1, Eqs. 3-11 & 3-12) at `Br > 2`, where
/// viscous dissipation causes heat to enter **both** walls.
///
/// Verifies:
/// 1. Exact wall shear stress `τ_xy = μ U / H` on both walls (to `< 1e-12`),
///    with opposite fluid-on-wall traction directions (`+x` on `YLo`, `−x` on
///    `YHi`) and equal `shear_magnitude`.
/// 2. Heat flux sign (`heat_into_wall > 0` on both `YLo` and `YHi` for `Br > 2`)
///    and first-order convergence of the boundary face flux evaluated on the
///    analytical midpoint profile to White's exact `q_lo`, `q_hi`, and global
///    work-heat balance `q_hi − q_lo = τ U`.
#[test]
fn couette_viscous_heating_shear_and_heat_flux() {
    let gas = air_gas();
    let mu = 1.0;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);

    let h = 1.0;
    let t0 = 300.0;
    let t1 = 350.0;
    let u_wall = 400.0;
    let br = mu * u_wall * u_wall / (k_exact * (t1 - t0));
    assert!(br > 2.0, "test expects Br > 2 so heat enters both walls");

    let tau_exact = mu * u_wall / h;
    let work_exact = tau_exact * u_wall;
    let q_lo_exact = -k_exact * (t1 - t0) / h - 0.5 * mu * u_wall * u_wall / h;
    let q_hi_exact = -k_exact * (t1 - t0) / h + 0.5 * mu * u_wall * u_wall / h;

    let mut q_lo_errs = Vec::new();
    let mut q_hi_errs = Vec::new();
    let mut net_energy_errs = Vec::new();

    for &ny in &[16usize, 32, 64] {
        let (nx, nz, ng) = (3, 1, 2);
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx,
            ny,
            nz,
            ng,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.3, h, 0.1],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });

        let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, 0);
                let y = mesh.cell_centroid(c)[1];
                let eta = y / h;
                let u_ex = u_wall * eta;
                let t_ex = t0
                    + (t1 - t0) * eta
                    + 0.5 * mu * u_wall * u_wall / k_exact * eta * (1.0 - eta);
                let rho = P0 / (R_GAS * t_ex);
                u[c] = gas.prim_to_cons(&PrimVar::new(rho, u_ex, 0.0, 0.0, P0, t_ex));
            }
        }

        let wall_lo = IsothermalWall::stationary(t0);
        let wall_hi = IsothermalWall::moving(t1, [u_wall, 0.0, 0.0]);
        fill_ghosts(
            &mesh,
            &mut u,
            &gas,
            [&SlipWall, &SlipWall, &wall_lo, &wall_hi, &SlipWall, &SlipWall],
        );

        let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr, None);
        let prof_lo = cache.boundary_profile(&mesh, BoundarySide::YLo);
        let prof_hi = cache.boundary_profile(&mesh, BoundarySide::YHi);
        let s_lo = prof_lo.sample(1, 0);
        let s_hi = prof_hi.sample(1, 0);

        // Linear velocity profile => wall shear stress is exact to round-off.
        assert!((s_lo.flux.stress[0] / tau_exact - 1.0).abs() < 1e-12);
        assert!((s_hi.flux.stress[0] / tau_exact - 1.0).abs() < 1e-12);
        assert!((s_lo.shear_magnitude() / tau_exact - 1.0).abs() < 1e-12);
        assert!((s_hi.shear_magnitude() / tau_exact - 1.0).abs() < 1e-12);

        // Fluid drags YLo in +x and YHi in -x.
        assert!((s_lo.traction_on_wall()[0] / tau_exact - 1.0).abs() < 1e-12);
        assert!((s_hi.traction_on_wall()[0] / (-tau_exact) - 1.0).abs() < 1e-12);
        assert!(s_lo.shear_traction_on_wall()[1] == 0.0);
        assert!(s_hi.shear_traction_on_wall()[1] == 0.0);

        // Integrated viscous forces on the two walls are equal and opposite.
        let f_lo = prof_lo.integrated_viscous_force_on_wall();
        let f_hi = prof_hi.integrated_viscous_force_on_wall();
        assert!((f_lo[0] + f_hi[0]).abs() < 1e-12 * tau_exact * prof_lo.total_area());
        assert!((prof_lo.mean_shear_magnitude() / tau_exact - 1.0).abs() < 1e-12);

        // For Br > 2, heat flows OUT of the fluid INTO both walls.
        assert!(s_lo.heat_into_wall() > 0.0);
        assert!(s_hi.heat_into_wall() > 0.0);

        // Energy flux into walls: stationary YLo equals heat_into_wall;
        // moving YHi equals heat_into_wall + traction_on_wall · u_wall = heat_into_wall - tau * U.
        assert!(
            (s_lo.energy_into_wall() - s_lo.heat_into_wall()).abs() < 1e-12 * work_exact,
            "Couette YLo energy_into_wall ({}) != heat_into_wall ({})",
            s_lo.energy_into_wall(),
            s_lo.heat_into_wall()
        );
        let expected_e_hi = s_hi.heat_into_wall() + s_hi.traction_on_wall()[0] * u_wall;
        assert!(
            (s_hi.energy_into_wall() - expected_e_hi).abs() < 1e-12 * work_exact,
            "Couette YHi energy_into_wall ({}) != heat_into_wall + traction·u ({expected_e_hi})",
            s_hi.energy_into_wall()
        );

        let net_energy_err = (s_lo.energy_into_wall() + s_hi.energy_into_wall()).abs() / work_exact;
        net_energy_errs.push(net_energy_err);

        q_lo_errs.push((s_lo.heat_axis() / q_lo_exact - 1.0).abs());
        q_hi_errs.push((s_hi.heat_axis() / q_hi_exact - 1.0).abs());

        if ny == 64 {
            // Total heat entering both walls approaches viscous work tau * U,
            // so total energy entering both walls (YLo + YHi) approaches 0.
            let q_out_both = s_lo.heat_into_wall() + s_hi.heat_into_wall();
            let balance_err = (q_out_both / work_exact - 1.0).abs();
            assert!(
                balance_err < 0.02,
                "Couette energy balance err at ny=64 too large: {balance_err}"
            );
            assert!(
                net_energy_err < 0.02,
                "Couette YLo + YHi net energy_into_wall err at ny=64 too large: {net_energy_err}"
            );
        }
    }

    // Halving dy halves the midpoint-reflection truncation error on quadratic T(y).
    let ratio_lo = q_lo_errs[0] / q_lo_errs[2];
    let ratio_hi = q_hi_errs[0] / q_hi_errs[2];
    let ratio_net_e = net_energy_errs[0] / net_energy_errs[2];
    assert!(
        (ratio_lo - 4.0).abs() < 0.05
            && (ratio_hi - 4.0).abs() < 0.05
            && (ratio_net_e - 4.0).abs() < 0.05,
        "expected ~4x error drop from ny=16 to ny=64, got lo={ratio_lo:.3}, hi={ratio_hi:.3}, net_e={ratio_net_e:.3}"
    );
}

/// Verify all six `BoundarySide` orientations (`XLo`, `XHi`, `YLo`, `YHi`,
/// `ZLo`, `ZHi`) for both heat flux and tangential shear stress.
#[test]
fn all_six_boundary_sides_signs_and_magnitudes() {
    let gas = air_gas();
    let mu = 0.5;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);

    let (nx, ny, nz, ng) = (6, 6, 6, 2);
    let l = 1.0;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0; 3],
        bounds_hi: [l; 3],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let t0 = 300.0;
    let dt = 60.0;
    let u_wall = 10.0;
    let q_exact = -k_exact * dt / l;
    let tau_exact = mu * u_wall / l;

    let cases: [(usize, usize, BoundarySide, BoundarySide); 3] = [
        (0, 1, BoundarySide::XLo, BoundarySide::XHi), // normal x, shear v(x)
        (1, 2, BoundarySide::YLo, BoundarySide::YHi), // normal y, shear w(y)
        (2, 0, BoundarySide::ZLo, BoundarySide::ZHi), // normal z, shear u(z)
    ];

    for (axis, vel_comp, lo_side, hi_side) in cases {
        let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let c = mesh.idx(i, j, k);
                    let pos = mesh.cell_centroid(c);
                    let s = pos[axis] / l;
                    let t = t0 + dt * s;
                    let rho = P0 / (R_GAS * t);
                    let mut vel = [0.0; 3];
                    vel[vel_comp] = u_wall * s;
                    u[c] = gas.prim_to_cons(&PrimVar::new(rho, vel[0], vel[1], vel[2], P0, t));
                }
            }
        }

        let mut hi_vel = [0.0; 3];
        hi_vel[vel_comp] = u_wall;
        let wall_lo = IsothermalWall::stationary(t0);
        let wall_hi = IsothermalWall::moving(t0 + dt, hi_vel);
        let mut bcs: [&dyn BoundaryCondition; 6] = [
            &SlipWall, &SlipWall, &SlipWall, &SlipWall, &SlipWall, &SlipWall,
        ];
        bcs[2 * axis] = &wall_lo;
        bcs[2 * axis + 1] = &wall_hi;
        fill_ghosts(&mesh, &mut u, &gas, bcs);

        let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr, None);
        let p_lo = cache.boundary_profile(&mesh, lo_side);
        let p_hi = cache.boundary_profile(&mesh, hi_side);

        assert!(
            (p_lo.mean_heat_into_wall() - (-q_exact)).abs() / q_exact.abs() < 1e-12,
            "axis {axis} lo mean_heat_into_wall mismatch"
        );
        assert!(
            (p_hi.mean_heat_into_wall() - q_exact).abs() / q_exact.abs() < 1e-12,
            "axis {axis} hi mean_heat_into_wall mismatch"
        );
        assert!(
            (p_lo.mean_shear_magnitude() / tau_exact - 1.0).abs() < 1e-12,
            "axis {axis} lo shear mismatch"
        );
        assert!(
            (p_hi.mean_shear_magnitude() / tau_exact - 1.0).abs() < 1e-12,
            "axis {axis} hi shear mismatch"
        );

        let s_lo = p_lo.sample(2, 2);
        let s_hi = p_hi.sample(2, 2);
        assert!((s_lo.traction_on_wall()[vel_comp] / tau_exact - 1.0).abs() < 1e-12);
        assert!((s_hi.traction_on_wall()[vel_comp] / (-tau_exact) - 1.0).abs() < 1e-12);
    }
}

/// `WallNormalColumn` stress and energy flux divergences must match
/// `field_efvm_solver::assemble_viscous_pr` to machine precision on a 1-D varying
/// Couette + conduction field.
#[test]
fn normal_column_matches_assemble_viscous_pr() {
    let gas = air_gas();
    let mu = 0.8;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);

    let (nx, ny, nz, ng) = (3, 12, 3, 2);
    let h = 1.0;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.3, h, 0.3],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let n = mesh.n_cells_total();
    let mut state = CfdState {
        u: vec![ConsVar::ZERO; n],
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, k);
                let y = mesh.cell_centroid(c)[1];
                let eta = y / h;
                // Deliberately nonlinear u(y) and T(y) so RHS is non-zero!
                let u_x = 120.0 * (eta + 0.3 * eta * (1.0 - eta));
                let t = 300.0 + 50.0 * eta + 40.0 * (std::f64::consts::PI * eta).sin();
                let rho = P0 / (R_GAS * t);
                state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, u_x, 0.0, 0.0, P0, t));
            }
        }
    }

    let wall_lo = IsothermalWall::stationary(300.0);
    let wall_hi = IsothermalWall::moving(350.0, [120.0, 0.0, 0.0]);
    fill_ghosts(
        &mesh,
        &mut state.u,
        &gas,
        [&SlipWall, &SlipWall, &wall_lo, &wall_hi, &SlipWall, &SlipWall],
    );

    assemble_viscous_pr(&mesh, &mut state, None, &gas, &visc, pr);
    let col = extract_wall_normal_column(
        &mesh,
        &state.u,
        None,
        &gas,
        &visc,
        pr,
        None,
        SolidWallThermal::Adiabatic,
        1,
        1,
        1,
    );

    assert_eq!(col.face_fluxes.len(), ny + 1);
    assert_eq!(col.stress_divergence.len(), ny);
    assert_eq!(col.energy_divergence.len(), ny);
    assert!((col.face_coords[0] - 0.0).abs() < 1e-14);
    assert!((col.face_coords[ny] - h).abs() < 1e-14);

    // Check against the solver's own RHS at every interior cell along the column.
    let mut max_rhs_scale = 0.0_f64;
    for j in 0..ny {
        let c = mesh.idx(1, j, 1);
        max_rhs_scale = max_rhs_scale.max(state.rhs[c].rho_e.abs());
        assert!(
            (col.stress_divergence[j][0] - state.rhs[c].rho_u).abs() < 1e-10,
            "j={j}: col stress_div={} vs solver rhs={}",
            col.stress_divergence[j][0],
            state.rhs[c].rho_u
        );
        assert!(
            (col.energy_divergence[j] - state.rhs[c].rho_e).abs() < 1e-8,
            "j={j}: col energy_div={} vs solver rhs={}",
            col.energy_divergence[j],
            state.rhs[c].rho_e
        );
    }
    assert!(max_rhs_scale > 1.0, "test must exercise non-zero viscous RHS");
}

/// IBM fluid↔solid face flux helper under both `SolidWallThermal::Adiabatic`
/// (zero conductive flux) and `SolidWallThermal::Isothermal` (exact Fourier
/// conduction across the fluid↔solid interface).
#[test]
fn ibm_face_flux_adiabatic_and_isothermal() {
    let gas = air_gas();
    let mu = 1.0;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);

    let (nx, ny_fluid, n_solid, nz, ng) = (3, 8, 2, 1, 2);
    let ny = ny_fluid + n_solid;
    let h = 1.0;
    let dy = h / ny_fluid as f64;
    let t0 = 300.0;
    let t1 = 400.0;
    let q_exact = -k_exact * (t1 - t0) / h;

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, -(n_solid as f64) * dy, 0.0],
        bounds_hi: [0.3, h, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let mut mask = SolidMask {
        solid: vec![false; mesh.n_cells_total()],
    };
    let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];

    // Solid slab for y < 0; linear conduction profile for y > 0, mirrored into
    // the solid ghost layer right below y = 0 so T_face(y=0) = t0.
    for kr in 0..nz + 2 * ng {
        for jr in 0..ny + 2 * ng {
            for ir in 0..nx + 2 * ng {
                let c = mesh.idx_raw(ir, jr, kr);
                let y = mesh.cell_centroid(c)[1];
                mask.solid[c] = y < 0.0;
                let t = t0 + (t1 - t0) * (y / h);
                let t_clamped = t.max(50.0);
                let rho = P0 / (R_GAS * t_clamped);
                u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t_clamped));
            }
        }
    }

    let cache = WallFluxCache::new(&mesh, &u, Some(&mask), &gas, &visc, pr, None);
    let ir = 1 + ng;
    let kr = ng;
    let raw_solid = [ir, ng + n_solid - 1, kr];
    let raw_fluid = [ir, ng + n_solid, kr];

    let f_adiab = cache.ibm_face_flux(
        &mesh,
        1,
        raw_solid,
        raw_fluid,
        &mask,
        SolidWallThermal::Adiabatic,
    );
    assert!(
        f_adiab.heat.abs() < 1e-14,
        "adiabatic IBM face must carry zero heat flux, got {}",
        f_adiab.heat
    );

    let f_iso = cache.ibm_face_flux(
        &mesh,
        1,
        raw_solid,
        raw_fluid,
        &mask,
        SolidWallThermal::Isothermal(t0),
    );
    assert!(
        (f_iso.heat / q_exact - 1.0).abs() < 1e-12,
        "isothermal IBM face heat mismatch: got {}, exact {q_exact}",
        f_iso.heat
    );

    // WallNormalColumn with mask reports zero divergence inside solid cells and
    // matches f_iso at the fluid↔solid face.
    let col = cache.normal_column(
        &mesh,
        1,
        1,
        0,
        Some(&mask),
        SolidWallThermal::Isothermal(t0),
    );
    assert_eq!(col.face_fluxes[n_solid], f_iso);
    for j in 0..n_solid {
        assert_eq!(col.stress_divergence[j], [0.0; 3]);
        assert_eq!(col.energy_divergence[j], 0.0);
    }
}

/// `WallFluxCache::ibm_face_flux_eos` under calorically perfect `IdealGas`:
/// must match the analytical conductive flux to machine precision on both
/// `(solid, fluid)` and `(fluid, solid)` faces, agree with `ibm_face_flux` on
/// mirrored constant-viscosity states, give zero conductive flux for
/// `Adiabatic`, and match `Isothermal` bit-for-bit under a uniform `Field`.
#[test]
fn ibm_face_flux_eos_ideal_gas_exact() {
    let gas = air_gas();
    let pr = Prandtl(PR);

    let (nx, ny_fluid, n_solid, nz, ng) = (3, 8, 2, 1, 2);
    // Solid slabs on both YLo (y < 0) and YHi (y > h) so both (solid, fluid)
    // and (fluid, solid) face orientations are exercised.
    let ny = ny_fluid + 2 * n_solid;
    let h = 1.0;
    let dy = h / ny_fluid as f64;
    let t0 = 300.0;
    let t1 = 400.0;

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, -(n_solid as f64) * dy, 0.0],
        bounds_hi: [0.3, h + (n_solid as f64) * dy, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let mut mask = SolidMask {
        solid: vec![false; mesh.n_cells_total()],
    };
    let mut u = vec![ConsVar::ZERO; mesh.n_cells_total()];
    for kr in 0..nz + 2 * ng {
        for jr in 0..ny + 2 * ng {
            for ir in 0..nx + 2 * ng {
                let c = mesh.idx_raw(ir, jr, kr);
                let y = mesh.cell_centroid(c)[1];
                mask.solid[c] = !(0.0..=h).contains(&y);
                let t = (t0 + (t1 - t0) * (y / h)).max(50.0);
                let rho = P0 / (R_GAS * t);
                u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
            }
        }
    }

    let ir = 1 + ng;
    let kr = ng;
    let lo_solid = [ir, ng + n_solid - 1, kr];
    let lo_fluid = [ir, ng + n_solid, kr];
    let hi_fluid = [ir, ng + n_solid + ny_fluid - 1, kr];
    let hi_solid = [ir, ng + n_solid + ny_fluid, kr];

    // Constant viscosity: exact match to analytical flux and to ibm_face_flux.
    let visc_const = Viscosity::Constant(1.0);
    let k_exact = thermal_conductivity_pr(1.0, GAMMA, R_GAS, pr);
    let q_exact = -k_exact * (t1 - t0) / h;
    let cache = WallFluxCache::new(&mesh, &u, Some(&mask), &gas, &visc_const, pr, None);

    let f_lo_old = cache.ibm_face_flux(
        &mesh,
        1,
        lo_solid,
        lo_fluid,
        &mask,
        SolidWallThermal::Isothermal(t0),
    );
    let f_lo_eos = cache.ibm_face_flux_eos(
        &mesh,
        1,
        lo_solid,
        lo_fluid,
        &mask,
        SolidWallThermal::Isothermal(t0),
        &gas,
    );
    assert!((f_lo_eos.heat / q_exact - 1.0).abs() < 1e-12);
    assert!((f_lo_eos.heat - f_lo_old.heat).abs() < 1e-12 * q_exact.abs());

    let f_hi_old = cache.ibm_face_flux(
        &mesh,
        1,
        hi_fluid,
        hi_solid,
        &mask,
        SolidWallThermal::Isothermal(t1),
    );
    let f_hi_eos = cache.ibm_face_flux_eos(
        &mesh,
        1,
        hi_fluid,
        hi_solid,
        &mask,
        SolidWallThermal::Isothermal(t1),
        &gas,
    );
    assert!((f_hi_eos.heat / q_exact - 1.0).abs() < 1e-12);
    assert!((f_hi_eos.heat - f_hi_old.heat).abs() < 1e-12 * q_exact.abs());

    // Uniform Field matches Isothermal bit-for-bit.
    let field_lo = SolidWallThermal::uniform_field(mesh.n_cells_total(), t0);
    let f_lo_field =
        cache.ibm_face_flux_eos(&mesh, 1, lo_solid, lo_fluid, &mask, &field_lo, &gas);
    assert_eq!(f_lo_field, f_lo_eos);

    // Adiabatic carries zero conductive flux.
    let f_adiab = cache.ibm_face_flux_eos(
        &mesh,
        1,
        lo_solid,
        lo_fluid,
        &mask,
        SolidWallThermal::Adiabatic,
        &gas,
    );
    assert!(f_adiab.heat.abs() < 1e-14);

    // Sutherland viscosity: wall conductivity evaluated at t_wall.
    let visc_suth = Viscosity::Sutherland;
    let cache_suth = WallFluxCache::new(&mesh, &u, Some(&mask), &gas, &visc_suth, pr, None);
    let q_lo_suth_exact =
        -thermal_conductivity_cp(visc_suth.mu(t0), gas.cp(t0), pr) * (t1 - t0) / h;
    let q_hi_suth_exact =
        -thermal_conductivity_cp(visc_suth.mu(t1), gas.cp(t1), pr) * (t1 - t0) / h;
    let f_lo_suth = cache_suth.ibm_face_flux_eos(
        &mesh,
        1,
        lo_solid,
        lo_fluid,
        &mask,
        SolidWallThermal::Isothermal(t0),
        &gas,
    );
    let f_hi_suth = cache_suth.ibm_face_flux_eos(
        &mesh,
        1,
        hi_fluid,
        hi_solid,
        &mask,
        SolidWallThermal::Isothermal(t1),
        &gas,
    );
    assert!((f_lo_suth.heat / q_lo_suth_exact - 1.0).abs() < 1e-12);
    assert!((f_hi_suth.heat / q_hi_suth_exact - 1.0).abs() < 1e-12);
}

/// `WallFluxCache::ibm_face_flux_eos` under variable-`c_p(T)` EOS models
/// (`ThermallyPerfectGas` and `EquilibriumAir`) at high wall temperatures:
/// evaluates `eos.cp(t_wall)` rather than `cp_ref = eos.cp(300.0)` and
/// recovers the exact analytical conductive wall heat flux even when solid
/// cells hold an ambient 300 K or clamped ghost state.
#[test]
fn ibm_face_flux_eos_variable_cp_high_temperature_wall() {
    let pr = Prandtl(PR);
    let (nx, ny_fluid, n_solid, nz, ng) = (3, 8, 2, 1, 2);
    let ny = ny_fluid + 2 * n_solid;
    let h = 1.0;
    let dy = h / ny_fluid as f64;

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, -(n_solid as f64) * dy, 0.0],
        bounds_hi: [0.3, h + (n_solid as f64) * dy, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });

    let mut mask = SolidMask {
        solid: vec![false; mesh.n_cells_total()],
    };
    for kr in 0..nz + 2 * ng {
        for jr in 0..ny + 2 * ng {
            for ir in 0..nx + 2 * ng {
                let c = mesh.idx_raw(ir, jr, kr);
                let y = mesh.cell_centroid(c)[1];
                mask.solid[c] = !(0.0..=h).contains(&y);
            }
        }
    }

    let ir = 1 + ng;
    let kr = ng;
    let lo_solid = [ir, ng + n_solid - 1, kr];
    let lo_fluid = [ir, ng + n_solid, kr];
    let hi_fluid = [ir, ng + n_solid + ny_fluid - 1, kr];
    let hi_solid = [ir, ng + n_solid + ny_fluid, kr];

    // --- 1. ThermallyPerfectGas at high wall temperature (2000 K / 2400 K) ---
    let tp = ThermallyPerfectGas::air();
    let t_wall_lo = 2000.0;
    let t_wall_hi = 2400.0;
    let cp_ref_tp = tp.cp(300.0);
    let cp_wall_lo = tp.cp(t_wall_lo);
    let cp_wall_hi = tp.cp(t_wall_hi);
    assert!(
        cp_wall_lo > 1.2 * cp_ref_tp && cp_wall_hi > cp_wall_lo,
        "expected strong variable-cp(T) growth: cp(300)={cp_ref_tp}, cp(2000)={cp_wall_lo}, cp(2400)={cp_wall_hi}"
    );

    // Fill fluid with linear T(y) from t_wall_lo to t_wall_hi; leave solid
    // cells at ambient 300 K (representing an unmirrored or cold-clamped solid
    // cell whose cached kappa uses cp_ref = eos.cp(300.0)).
    let mut u_tp = vec![ConsVar::ZERO; mesh.n_cells_total()];
    for kr_i in 0..nz + 2 * ng {
        for jr_i in 0..ny + 2 * ng {
            for ir_i in 0..nx + 2 * ng {
                let c = mesh.idx_raw(ir_i, jr_i, kr_i);
                let y = mesh.cell_centroid(c)[1];
                let t = if mask.solid[c] {
                    300.0
                } else {
                    t_wall_lo + (t_wall_hi - t_wall_lo) * (y / h)
                };
                let rho = P0 / (tp.r_gas() * t);
                u_tp[c] = tp.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
            }
        }
    }

    for visc in [Viscosity::Constant(0.05), Viscosity::Sutherland] {
        let cache_tp = WallFluxCache::new(&mesh, &u_tp, Some(&mask), &tp, &visc, pr, None);
        let q_lo_exact =
            -thermal_conductivity_cp(visc.mu(t_wall_lo), cp_wall_lo, pr) * (t_wall_hi - t_wall_lo)
                / h;
        let q_lo_cp_ref =
            -thermal_conductivity_cp(visc.mu(t_wall_lo), cp_ref_tp, pr) * (t_wall_hi - t_wall_lo)
                / h;
        let q_hi_exact =
            -thermal_conductivity_cp(visc.mu(t_wall_hi), cp_wall_hi, pr) * (t_wall_hi - t_wall_lo)
                / h;

        let f_lo = cache_tp.ibm_face_flux_eos(
            &mesh,
            1,
            lo_solid,
            lo_fluid,
            &mask,
            SolidWallThermal::Isothermal(t_wall_lo),
            &tp,
        );
        let f_hi = cache_tp.ibm_face_flux_eos(
            &mesh,
            1,
            hi_fluid,
            hi_solid,
            &mask,
            SolidWallThermal::Isothermal(t_wall_hi),
            &tp,
        );

        assert!(
            (f_lo.heat / q_lo_exact - 1.0).abs() < 1e-12,
            "TP YLo flux mismatch ({visc:?}): got {}, exact {q_lo_exact}",
            f_lo.heat
        );
        assert!(
            (f_hi.heat / q_hi_exact - 1.0).abs() < 1e-12,
            "TP YHi flux mismatch ({visc:?}): got {}, exact {q_hi_exact}",
            f_hi.heat
        );
        assert!(
            (f_lo.heat / q_lo_cp_ref - cp_wall_lo / cp_ref_tp).abs() < 1e-12,
            "TP YLo flux must scale with cp(t_wall)/cp(300.0)"
        );

        // Spatially varying SolidWallThermal::Field with distinct wall
        // temperatures on the lower and upper solid slabs.
        let mut field = vec![300.0; mesh.n_cells_total()];
        field[mesh.idx_raw(lo_solid[0], lo_solid[1], lo_solid[2])] = t_wall_lo;
        field[mesh.idx_raw(hi_solid[0], hi_solid[1], hi_solid[2])] = t_wall_hi;
        let thermal_field = SolidWallThermal::Field(field);
        assert_eq!(
            cache_tp.ibm_face_flux_eos(&mesh, 1, lo_solid, lo_fluid, &mask, &thermal_field, &tp),
            f_lo
        );
        assert_eq!(
            cache_tp.ibm_face_flux_eos(&mesh, 1, hi_fluid, hi_solid, &mask, &thermal_field, &tp),
            f_hi
        );
    }

    // --- 2. EquilibriumAir at dissociating high wall temperature (2500 K) ---
    let eq = EquilibriumAir::air();
    let t_eq_lo = 2500.0;
    let t_eq_hi = 2700.0;
    let cp_ref_eq = eq.cp(300.0);
    let cp_eq_lo = eq.cp(t_eq_lo);
    let cp_eq_hi = eq.cp(t_eq_hi);
    assert!(
        cp_eq_lo > 1.3 * cp_ref_eq && cp_eq_hi > cp_eq_lo,
        "expected dissociating EquilibriumAir cp(T) growth: cp(300)={cp_ref_eq}, cp(2500)={cp_eq_lo}, cp(2700)={cp_eq_hi}"
    );

    let mut u_eq = vec![ConsVar::ZERO; mesh.n_cells_total()];
    for kr_i in 0..nz + 2 * ng {
        for jr_i in 0..ny + 2 * ng {
            for ir_i in 0..nx + 2 * ng {
                let c = mesh.idx_raw(ir_i, jr_i, kr_i);
                let y = mesh.cell_centroid(c)[1];
                let t = if mask.solid[c] {
                    300.0
                } else {
                    t_eq_lo + (t_eq_hi - t_eq_lo) * (y / h)
                };
                let rho = eq.density_from_p_t_eq(P0, t);
                u_eq[c] = eq.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
            }
        }
    }

    let visc_suth = Viscosity::Sutherland;
    let cache_eq = WallFluxCache::new(&mesh, &u_eq, Some(&mask), &eq, &visc_suth, pr, None);
    let c_lo_fluid = mesh.idx_raw(lo_fluid[0], lo_fluid[1], lo_fluid[2]);
    let c_hi_fluid = mesh.idx_raw(hi_fluid[0], hi_fluid[1], hi_fluid[2]);
    let t_lo_fluid = eq.cons_to_prim(&u_eq[c_lo_fluid]).t;
    let t_hi_fluid = eq.cons_to_prim(&u_eq[c_hi_fluid]).t;

    let q_eq_lo_exact =
        -thermal_conductivity_cp(visc_suth.mu(t_eq_lo), cp_eq_lo, pr) * (t_lo_fluid - t_eq_lo)
            / (0.5 * dy);
    let q_eq_hi_exact =
        -thermal_conductivity_cp(visc_suth.mu(t_eq_hi), cp_eq_hi, pr) * (t_eq_hi - t_hi_fluid)
            / (0.5 * dy);
    let q_eq_lo_cp_ref =
        -thermal_conductivity_cp(visc_suth.mu(t_eq_lo), cp_ref_eq, pr) * (t_lo_fluid - t_eq_lo)
            / (0.5 * dy);

    let f_eq_lo = cache_eq.ibm_face_flux_eos(
        &mesh,
        1,
        lo_solid,
        lo_fluid,
        &mask,
        SolidWallThermal::Isothermal(t_eq_lo),
        &eq,
    );
    let f_eq_hi = cache_eq.ibm_face_flux_eos(
        &mesh,
        1,
        hi_fluid,
        hi_solid,
        &mask,
        SolidWallThermal::Isothermal(t_eq_hi),
        &eq,
    );

    assert!(
        (f_eq_lo.heat / q_eq_lo_exact - 1.0).abs() < 1e-11,
        "EquilibriumAir YLo flux mismatch: got {}, exact {q_eq_lo_exact}",
        f_eq_lo.heat
    );
    assert!(
        (f_eq_hi.heat / q_eq_hi_exact - 1.0).abs() < 1e-11,
        "EquilibriumAir YHi flux mismatch: got {}, exact {q_eq_hi_exact}",
        f_eq_hi.heat
    );
    assert!(
        (f_eq_lo.heat / q_eq_lo_cp_ref - cp_eq_lo / cp_ref_eq).abs() < 1e-11,
        "EquilibriumAir YLo flux must scale with cp(t_wall)/cp(300.0)"
    );
}

#[test]
fn ibm_face_flux_cold_wall_sutherland_matches_assemble_viscous_pr_thermal() {
    let gas = air_gas();
    let visc = Viscosity::Sutherland;
    let pr = Prandtl::AIR;
    let t_wall = 294.44_f64;
    let t_fluid = 2263.4_f64; // T_fluid / T_wall = 7.69 > 2
    let p0 = 35_231.8_f64;
    let rho0 = p0 / (gas.r_gas * t_fluid);

    let (nx, ny_fluid, n_solid, nz, ng) = (3, 4, 2, 1, 2);
    let ny = ny_fluid + n_solid;
    let dy = 0.25;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, -(n_solid as f64) * dy, 0.0],
        bounds_hi: [0.75, (ny_fluid as f64) * dy, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let n = mesh.n_cells_total();
    // Density- and temperature-symmetric solid ghost state (T_g = T_fluid).
    let u_hot = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_fluid));
    let solid: Vec<bool> = (0..n).map(|c| mesh.cell_centroid(c)[1] < 0.0).collect();
    let mask = SolidMask { solid };
    let mut state = CfdState {
        u: vec![u_hot; n],
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };

    let solid_thermal = SolidWallThermal::Isothermal(t_wall);
    field_efvm_solver::assemble_viscous_pr_thermal(
        &mesh,
        &mut state,
        Some(&mask),
        &gas,
        &visc,
        pr,
        &solid_thermal,
    );

    let cache = WallFluxCache::new(&mesh, &state.u, Some(&mask), &gas, &visc, pr, None);
    let ir = 1 + ng;
    let kr = ng;
    let raw_solid = [ir, ng + n_solid - 1, kr];
    let raw_fluid = [ir, ng + n_solid, kr];
    let f_iso = cache.ibm_face_flux(&mesh, 1, raw_solid, raw_fluid, &mask, &solid_thermal);
    let field_thermal = SolidWallThermal::uniform_field(n, t_wall);
    let f_field = cache.ibm_face_flux(&mesh, 1, raw_solid, raw_fluid, &mask, &field_thermal);
    assert_eq!(f_field.heat.to_bits(), f_iso.heat.to_bits());
    assert_eq!(f_field.energy.to_bits(), f_iso.energy.to_bits());

    // At the first fluid cell above y = 0, only the bottom wall face conducts heat:
    // rhs.rho_e = (0 - f_iso.energy) / dy = f_iso.heat / dy (since u = 0 => energy = -heat).
    let c_fluid = mesh.idx_raw(raw_fluid[0], raw_fluid[1], raw_fluid[2]);
    let expected_rhs = -f_iso.energy / dy;
    assert_eq!(
        expected_rhs.to_bits(),
        state.rhs[c_fluid].rho_e.to_bits(),
        "WallFluxCache::ibm_face_flux must match assemble_viscous_pr_thermal bit-for-bit"
    );

    // Also verify against the analytical Sutherland wall-averaged conductivity.
    let k_w = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
    let k_f = thermal_conductivity_pr(visc.mu(t_fluid), gas.gamma, gas.r_gas, pr);
    let q_expected = -0.5 * (k_w + k_f) * (t_fluid - t_wall) / (0.5 * dy);
    let rel_err = (f_iso.heat - q_expected).abs() / q_expected.abs();
    assert!(
        rel_err < 1e-12,
        "cold-wall Sutherland ibm_face_flux mismatch: got {}, expected {q_expected} (rel_err={rel_err:.3e})",
        f_iso.heat
    );
}

/// On non-uniform geometrically stretched Cartesian grids (`w_solid != w_fluid`),
/// both `WallFluxCache::ibm_face_flux` and `WallFluxCache::ibm_face_flux_eos`
/// must use `viscous_neighbour_thermal_at_stretched` so wall-flux diagnostics
/// match `field_efvm_solver` (`assemble_viscous_pr_thermal` and `assemble_viscous_soa`)
/// and recover the exact stretched conductive gradient `(T_f - T_w) / (0.5 * w_fluid)`
/// for both `Isothermal` and `SolidWallThermal::Field` walls on `(fluid, solid)`
/// and `(solid, fluid)` face orientations.
#[test]
fn ibm_face_flux_and_eos_stretched_cartesian_matches_solver_and_exact() {
    use field_efvm_eos::TransportModel;
    use field_efvm_solver::{assemble_viscous_pr_thermal, assemble_viscous_soa, ViscousScratch};

    let x_edges = UniformMeshConfig::geometric_edges(6, 0.0, 1.0, 1.35);
    let y_edges = UniformMeshConfig::geometric_edges(6, 0.0, 1.0, 1.45);
    let ng = 2;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 6,
        ny: 6,
        nz: 1,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 0.1],
        x_edges: Some(x_edges.clone()),
        y_edges: Some(y_edges.clone()),
        z_edges: None,
    });

    let gas = air_gas();
    let pr = Prandtl::AIR;
    let t_wall = 294.4444;
    let t_fluid = 2200.0;
    let p0 = 35_000.0;
    let n = mesh.n_cells_total();
    let rho0 = p0 / (gas.r_gas * t_fluid);
    let u_hot = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_fluid));
    let u = vec![u_hot; n];

    // --- Case 1: x-normal (fluid, solid) face at x = x_edges[4] (w_solid > w_fluid) ---
    let mask_x = SolidMask {
        solid: (0..n).map(|c| mesh.cell_centroid(c)[0] > x_edges[4]).collect(),
    };
    let raw_fx = [ng + 3, ng + 2, ng];
    let raw_sx = [ng + 4, ng + 2, ng];
    let c_fx = mesh.idx_raw(raw_fx[0], raw_fx[1], raw_fx[2]);
    let dx_f = mesh.spacing(0, 3);
    let dx_s = mesh.spacing(0, 4);
    let h_x = 0.5 * (dx_f + dx_s);
    assert!(
        (dx_s / dx_f - 1.35).abs() < 1e-10 && (h_x / dx_f - 1.0).abs() > 0.15,
        "expected strong x stretching: dx_f={dx_f}, dx_s={dx_s}, h_x={h_x}"
    );

    // Constant viscosity: ibm_face_flux and ibm_face_flux_eos both match field_efvm_solver bit-for-bit.
    let visc_const = Viscosity::Constant(0.05);
    let transport_const = TransportModel::from_resources(visc_const, pr);
    let mut state_aos = CfdState {
        u: u.clone(),
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };
    let mut state_soa = CfdState {
        u: u.clone(),
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };
    let mut scratch = ViscousScratch::default();
    assemble_viscous_pr_thermal(
        &mesh,
        &mut state_aos,
        Some(&mask_x),
        &gas,
        &visc_const,
        pr,
        SolidWallThermal::Isothermal(t_wall),
    );
    assemble_viscous_soa(
        &mesh,
        &mut state_soa,
        Some(&mask_x),
        &gas,
        transport_const,
        SolidWallThermal::Isothermal(t_wall),
        &mut scratch,
    );
    let cache_const = WallFluxCache::new(&mesh, &u, Some(&mask_x), &gas, &visc_const, pr, None);
    let f_x_iso = cache_const.ibm_face_flux(
        &mesh,
        0,
        raw_fx,
        raw_sx,
        &mask_x,
        SolidWallThermal::Isothermal(t_wall),
    );
    let f_x_eos = cache_const.ibm_face_flux_eos(
        &mesh,
        0,
        raw_fx,
        raw_sx,
        &mask_x,
        SolidWallThermal::Isothermal(t_wall),
        &gas,
    );
    let field_x = SolidWallThermal::uniform_field(n, t_wall);
    let f_x_eos_field =
        cache_const.ibm_face_flux_eos(&mesh, 0, raw_fx, raw_sx, &mask_x, &field_x, &gas);
    assert_eq!(f_x_eos, f_x_iso);
    assert_eq!(f_x_eos_field, f_x_eos);
    let expected_rhs_x = f_x_eos.energy / dx_f;
    assert_eq!(expected_rhs_x.to_bits(), state_aos.rhs[c_fx].rho_e.to_bits());
    assert_eq!(expected_rhs_x.to_bits(), state_soa.rhs[c_fx].rho_e.to_bits());

    // normal_column energy divergence at fluid cell i = 3 matches field_efvm_solver bit-for-bit.
    let col_x = cache_const.normal_column(
        &mesh,
        0,
        2,
        0,
        Some(&mask_x),
        SolidWallThermal::Isothermal(t_wall),
    );
    assert_eq!(
        col_x.energy_divergence[3].to_bits(),
        state_aos.rhs[c_fx].rho_e.to_bits()
    );

    // Adiabatic carries zero conductive flux on stretched mesh.
    let f_x_adiab = cache_const.ibm_face_flux_eos(
        &mesh,
        0,
        raw_fx,
        raw_sx,
        &mask_x,
        SolidWallThermal::Adiabatic,
        &gas,
    );
    assert!(f_x_adiab.heat.abs() < 1e-14);

    // Sutherland viscosity on stretched x-normal face:
    // ibm_face_flux matches assemble_viscous_pr_thermal bit-for-bit;
    // ibm_face_flux_eos matches exact wall-evaluated conductivity with stretched gradient.
    let visc_suth = Viscosity::Sutherland;
    let mut state_suth = CfdState {
        u: u.clone(),
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };
    assemble_viscous_pr_thermal(
        &mesh,
        &mut state_suth,
        Some(&mask_x),
        &gas,
        &visc_suth,
        pr,
        SolidWallThermal::Isothermal(t_wall),
    );
    let cache_suth = WallFluxCache::new(&mesh, &u, Some(&mask_x), &gas, &visc_suth, pr, None);
    let f_x_suth = cache_suth.ibm_face_flux(
        &mesh,
        0,
        raw_fx,
        raw_sx,
        &mask_x,
        SolidWallThermal::Isothermal(t_wall),
    );
    assert_eq!(
        (f_x_suth.energy / dx_f).to_bits(),
        state_suth.rhs[c_fx].rho_e.to_bits(),
        "stretched Sutherland ibm_face_flux must match assemble_viscous_pr_thermal bit-for-bit"
    );
    let f_x_suth_eos = cache_suth.ibm_face_flux_eos(
        &mesh,
        0,
        raw_fx,
        raw_sx,
        &mask_x,
        SolidWallThermal::Isothermal(t_wall),
        &gas,
    );
    // Heat flows in +x (fluid on lo -> solid on hi): q_x = -k_w * (t_wall - t_fluid) / (0.5 * dx_f) > 0.
    let k_w_suth = thermal_conductivity_cp(visc_suth.mu(t_wall), gas.cp(t_wall), pr);
    let q_x_exact = -k_w_suth * (t_wall - t_fluid) / (0.5 * dx_f);
    assert!(
        (f_x_suth_eos.heat / q_x_exact - 1.0).abs() < 1e-12,
        "stretched x-normal Sutherland ibm_face_flux_eos mismatch: got {}, exact {q_x_exact}",
        f_x_suth_eos.heat
    );

    // --- Case 2: y-normal (solid, fluid) face at y = y_edges[2] (w_fluid > w_solid) ---
    let mask_y = SolidMask {
        solid: (0..n).map(|c| mesh.cell_centroid(c)[1] < y_edges[2]).collect(),
    };
    let raw_sy = [ng + 2, ng + 1, ng];
    let raw_fy = [ng + 2, ng + 2, ng];
    let c_fy = mesh.idx_raw(raw_fy[0], raw_fy[1], raw_fy[2]);
    let dy_s = mesh.spacing(1, 1);
    let dy_f = mesh.spacing(1, 2);
    let h_y = 0.5 * (dy_s + dy_f);
    assert!(
        (dy_f / dy_s - 1.45).abs() < 1e-10 && (h_y / dy_f - 1.0).abs() > 0.15,
        "expected strong y stretching: dy_s={dy_s}, dy_f={dy_f}, h_y={h_y}"
    );

    let mut state_y = CfdState {
        u: u.clone(),
        rhs: vec![ConsVar::ZERO; n],
        u0: vec![ConsVar::ZERO; n],
    };
    let mut field_y_vec = vec![300.0; n];
    let c_sy = mesh.idx_raw(raw_sy[0], raw_sy[1], raw_sy[2]);
    let t_wall_y = 512.5;
    field_y_vec[c_sy] = t_wall_y;
    let field_y = SolidWallThermal::Field(field_y_vec);

    assemble_viscous_pr_thermal(&mesh, &mut state_y, Some(&mask_y), &gas, &visc_suth, pr, &field_y);
    let cache_y = WallFluxCache::new(&mesh, &u, Some(&mask_y), &gas, &visc_suth, pr, None);
    let f_y_field = cache_y.ibm_face_flux(&mesh, 1, raw_sy, raw_fy, &mask_y, &field_y);
    assert_eq!(
        (-f_y_field.energy / dy_f).to_bits(),
        state_y.rhs[c_fy].rho_e.to_bits(),
        "stretched y-normal SolidWallThermal::Field ibm_face_flux must match field_efvm_solver bit-for-bit"
    );

    let f_y_eos_field =
        cache_y.ibm_face_flux_eos(&mesh, 1, raw_sy, raw_fy, &mask_y, &field_y, &gas);
    let f_y_eos_iso = cache_y.ibm_face_flux_eos(
        &mesh,
        1,
        raw_sy,
        raw_fy,
        &mask_y,
        SolidWallThermal::Isothermal(t_wall_y),
        &gas,
    );
    assert_eq!(f_y_eos_field, f_y_eos_iso);
    let k_wy = thermal_conductivity_cp(visc_suth.mu(t_wall_y), gas.cp(t_wall_y), pr);
    let q_y_exact = -k_wy * (t_fluid - t_wall_y) / (0.5 * dy_f);
    assert!(
        (f_y_eos_field.heat / q_y_exact - 1.0).abs() < 1e-12,
        "stretched y-normal Field ibm_face_flux_eos mismatch: got {}, exact {q_y_exact}",
        f_y_eos_field.heat
    );
}

/// `WallFluxCache::ibm_face_flux_eos` on a non-uniform stretched Cartesian grid
/// under variable-`c_p(T)` EOS models (`ThermallyPerfectGas` and `EquilibriumAir`):
/// recovers the exact stretched analytical wall heat flux
/// `-k(mu(t_wall), eos.cp(t_wall), pr) * (T_fluid - t_wall) / (0.5 * w_fluid)`
/// on both `(solid, fluid)` and `(fluid, solid)` stretched faces for both
/// `Isothermal` and spatially varying `SolidWallThermal::Field` policies.
#[test]
fn ibm_face_flux_eos_stretched_cartesian_variable_cp() {
    let pr = Prandtl(PR);
    let (nx, ny, nz, ng) = (3, 10, 1, 2);
    let y_edges = UniformMeshConfig::geometric_edges(ny, 0.0, 1.0, 1.35);
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.3, 1.0, 0.1],
        x_edges: None,
        y_edges: Some(y_edges.clone()),
        z_edges: None,
    });

    let y_lo_wall = y_edges[2];
    let y_hi_wall = y_edges[8];
    let h_chan = y_hi_wall - y_lo_wall;
    let n = mesh.n_cells_total();
    let mask = SolidMask {
        solid: (0..n)
            .map(|c| {
                let y = mesh.cell_centroid(c)[1];
                !(y_lo_wall..=y_hi_wall).contains(&y)
            })
            .collect(),
    };

    let ir = 1 + ng;
    let kr = ng;
    let lo_solid = [ir, ng + 1, kr];
    let lo_fluid = [ir, ng + 2, kr];
    let hi_fluid = [ir, ng + 7, kr];
    let hi_solid = [ir, ng + 8, kr];
    let dy_lo_f = mesh.spacing(1, 2);
    let dy_hi_f = mesh.spacing(1, 7);
    let c_lo_f = mesh.idx_raw(lo_fluid[0], lo_fluid[1], lo_fluid[2]);
    let c_hi_f = mesh.idx_raw(hi_fluid[0], hi_fluid[1], hi_fluid[2]);

    // --- 1. ThermallyPerfectGas at 2000 K / 2400 K ---
    let tp = ThermallyPerfectGas::air();
    let t_wall_lo = 2000.0;
    let t_wall_hi = 2400.0;
    let mut u_tp = vec![ConsVar::ZERO; n];
    for (c, slot) in u_tp.iter_mut().enumerate() {
        let y = mesh.cell_centroid(c)[1];
        let t = if mask.solid[c] {
            300.0
        } else {
            t_wall_lo + (t_wall_hi - t_wall_lo) * ((y - y_lo_wall) / h_chan)
        };
        let rho = P0 / (tp.r_gas() * t);
        *slot = tp.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
    }

    let mut field_tp_vec = vec![300.0; n];
    field_tp_vec[mesh.idx_raw(lo_solid[0], lo_solid[1], lo_solid[2])] = t_wall_lo;
    field_tp_vec[mesh.idx_raw(hi_solid[0], hi_solid[1], hi_solid[2])] = t_wall_hi;
    let field_tp = SolidWallThermal::Field(field_tp_vec);

    for visc in [Viscosity::Constant(0.05), Viscosity::Sutherland] {
        let cache_tp = WallFluxCache::new(&mesh, &u_tp, Some(&mask), &tp, &visc, pr, None);
        let q_lo_exact = -thermal_conductivity_cp(visc.mu(t_wall_lo), tp.cp(t_wall_lo), pr)
            * (t_wall_hi - t_wall_lo)
            / h_chan;
        let q_hi_exact = -thermal_conductivity_cp(visc.mu(t_wall_hi), tp.cp(t_wall_hi), pr)
            * (t_wall_hi - t_wall_lo)
            / h_chan;

        let f_lo = cache_tp.ibm_face_flux_eos(
            &mesh,
            1,
            lo_solid,
            lo_fluid,
            &mask,
            SolidWallThermal::Isothermal(t_wall_lo),
            &tp,
        );
        let f_hi = cache_tp.ibm_face_flux_eos(
            &mesh,
            1,
            hi_fluid,
            hi_solid,
            &mask,
            SolidWallThermal::Isothermal(t_wall_hi),
            &tp,
        );
        assert!(
            (f_lo.heat / q_lo_exact - 1.0).abs() < 1e-12,
            "stretched TP YLo flux mismatch ({visc:?}): got {}, exact {q_lo_exact}",
            f_lo.heat
        );
        assert!(
            (f_hi.heat / q_hi_exact - 1.0).abs() < 1e-12,
            "stretched TP YHi flux mismatch ({visc:?}): got {}, exact {q_hi_exact}",
            f_hi.heat
        );
        assert_eq!(
            cache_tp.ibm_face_flux_eos(&mesh, 1, lo_solid, lo_fluid, &mask, &field_tp, &tp),
            f_lo
        );
        assert_eq!(
            cache_tp.ibm_face_flux_eos(&mesh, 1, hi_fluid, hi_solid, &mask, &field_tp, &tp),
            f_hi
        );
    }

    // --- 2. EquilibriumAir at 2500 K / 2700 K ---
    let eq = EquilibriumAir::air();
    let t_eq_lo = 2500.0;
    let t_eq_hi = 2700.0;
    let mut u_eq = vec![ConsVar::ZERO; n];
    for (c, slot) in u_eq.iter_mut().enumerate() {
        let y = mesh.cell_centroid(c)[1];
        let t = if mask.solid[c] {
            300.0
        } else {
            t_eq_lo + (t_eq_hi - t_eq_lo) * ((y - y_lo_wall) / h_chan)
        };
        let rho = eq.density_from_p_t_eq(P0, t);
        *slot = eq.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P0, t));
    }

    let visc_suth = Viscosity::Sutherland;
    let cache_eq = WallFluxCache::new(&mesh, &u_eq, Some(&mask), &eq, &visc_suth, pr, None);
    let t_lo_f = eq.cons_to_prim(&u_eq[c_lo_f]).t;
    let t_hi_f = eq.cons_to_prim(&u_eq[c_hi_f]).t;
    let q_eq_lo_exact = -thermal_conductivity_cp(visc_suth.mu(t_eq_lo), eq.cp(t_eq_lo), pr)
        * (t_lo_f - t_eq_lo)
        / (0.5 * dy_lo_f);
    let q_eq_hi_exact = -thermal_conductivity_cp(visc_suth.mu(t_eq_hi), eq.cp(t_eq_hi), pr)
        * (t_eq_hi - t_hi_f)
        / (0.5 * dy_hi_f);

    let mut field_eq_vec = vec![300.0; n];
    field_eq_vec[mesh.idx_raw(lo_solid[0], lo_solid[1], lo_solid[2])] = t_eq_lo;
    field_eq_vec[mesh.idx_raw(hi_solid[0], hi_solid[1], hi_solid[2])] = t_eq_hi;
    let field_eq = SolidWallThermal::Field(field_eq_vec);

    let f_eq_lo = cache_eq.ibm_face_flux_eos(&mesh, 1, lo_solid, lo_fluid, &mask, &field_eq, &eq);
    let f_eq_hi = cache_eq.ibm_face_flux_eos(&mesh, 1, hi_fluid, hi_solid, &mask, &field_eq, &eq);
    assert!(
        (f_eq_lo.heat / q_eq_lo_exact - 1.0).abs() < 1e-11,
        "stretched EquilibriumAir YLo flux mismatch: got {}, exact {q_eq_lo_exact}",
        f_eq_lo.heat
    );
    assert!(
        (f_eq_hi.heat / q_eq_hi_exact - 1.0).abs() < 1e-11,
        "stretched EquilibriumAir YHi flux mismatch: got {}, exact {q_eq_hi_exact}",
        f_eq_hi.heat
    );
}
