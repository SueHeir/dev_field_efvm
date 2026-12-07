//! Unit tests for `cfd_diag::wall_flux` against analytical steady conduction
//! and compressible Couette profiles, stretched grids, all six `BoundarySide`
//! orientations, `cfd_solver::assemble_viscous_pr` consistency, and IBM
//! fluid↔solid faces.
//!
//! Pure unit tests: no `App`, no `FieldDefaultPlugins`, no MPI.

use cfd_boundary::{BoundaryCondition, IsothermalWall, SlipWall};
use cfd_diag::wall_flux::{
    extract_boundary_wall_flux, extract_wall_normal_column, WallFluxCache,
};
use cfd_eos::{thermal_conductivity_pr, Eos, IdealGas, Prandtl, Viscosity};
use cfd_solver::assemble_viscous_pr;
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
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
/// `cfd_boundary::boundary_system`).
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

    let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr);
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
    let oneshot = extract_boundary_wall_flux(&mesh, &u, None, &gas, &visc, pr, BoundarySide::YLo);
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

    let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr);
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

        let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr);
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

        let cache = WallFluxCache::new(&mesh, &u, None, &gas, &visc, pr);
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
/// `cfd_solver::assemble_viscous_pr` to machine precision on a 1-D varying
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

    let cache = WallFluxCache::new(&mesh, &u, Some(&mask), &gas, &visc, pr);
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
