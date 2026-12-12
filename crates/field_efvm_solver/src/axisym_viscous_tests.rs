//! Unit tests for the 2-D axisymmetric `(r, z)` viscous + heat-conduction
//! operator in [`crate::axisym_viscous`].

use super::*;
use field_efvm_eos::{IdealGas, Prandtl, Viscosity};
use field_efvm_state::{CfdState, ConsVar, SolidWallThermal};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};

const GAS: IdealGas = IdealGas { gamma: 1.4, r_gas: 287.058 };
const MU: f64 = 0.25;
const VISC: Viscosity = Viscosity::Constant(MU);

fn axisym_mesh_rz(
    nr: usize,
    nz: usize,
    (r_lo, r_hi): (f64, f64),
    (z_lo, z_hi): (f64, f64),
    r_edges: Option<Vec<f64>>,
    z_edges: Option<Vec<f64>>,
) -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: nr,
        ny: nz,
        nz: 1,
        ng: 2,
        bounds_lo: [r_lo, z_lo, 0.0],
        bounds_hi: [r_hi, z_hi, 1.0],
        x_edges: r_edges,
        y_edges: z_edges,
        z_edges: None,
    })
}

fn axisym_mesh_zr(
    nz: usize,
    nr: usize,
    z_lo: f64,
    z_hi: f64,
    r_lo: f64,
    r_hi: f64,
) -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: nz,
        ny: nr,
        nz: 1,
        ng: 2,
        bounds_lo: [z_lo, r_lo, 0.0],
        bounds_hi: [z_hi, r_hi, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    })
}

fn fill_state(
    mesh: &UniformMesh,
    axes: AxisymAxes,
    field: impl Fn(f64, f64) -> ([f64; 3], f64),
) -> CfdState {
    let n = mesh.n_cells_total();
    let mut u = vec![ConsVar::ZERO; n];
    for (c, slot) in u.iter_mut().enumerate() {
        let xc = mesh.cell_centroid(c);
        let r = xc[axes.radial_axis];
        let z = xc[axes.axial_axis];
        let ([u_r, u_z, u_t], temp) = field(r, z);
        let mut vel = [0.0; 3];
        vel[axes.radial_axis] = u_r;
        vel[axes.axial_axis] = u_z;
        vel[axes.azimuthal_axis()] = u_t;
        let rho = 1.2;
        let p = rho * GAS.r_gas * temp;
        let ke = 0.5 * rho * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
        *slot = ConsVar::new(
            rho,
            rho * vel[0],
            rho * vel[1],
            rho * vel[2],
            p / (GAS.gamma - 1.0) + ke,
        );
    }
    CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] }
}

#[test]
fn uniform_axial_translation_gives_zero_rhs_at_axis() {
    let mesh = axisym_mesh_rz(12, 8, (0.0, 1.2), (0.0, 0.8), None, None);
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |_r, _z| ([0.0, 42.0, 0.0], 300.0));
    assemble_axisym_viscous(
        &mesh,
        &mut state,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
    );
    let [nr, nz, _] = mesh.dims();
    for iz in 0..nz {
        for ir in 0..nr {
            let c = mesh.idx(ir, iz, 0);
            let r = state.rhs[c];
            assert!(r.rho.abs() == 0.0);
            assert!(r.rho_u.abs() < 1e-13, "rho_u={}", r.rho_u);
            assert!(r.rho_v.abs() < 1e-13, "rho_v={}", r.rho_v);
            assert!(r.rho_w.abs() < 1e-13, "rho_w={}", r.rho_w);
            assert!(r.rho_e.abs() < 1e-11, "rho_e={}", r.rho_e);
        }
    }
}

#[test]
fn linear_axisym_straining_exact_hoop_cancellation_and_dissipation() {
    // u_r = a r, u_z = b z, u_theta = 0, T = const, mu = const:
    //   div(u) = 2a + b
    //   tau_rr = tau_tt = (2/3) mu (a - b)  (constant everywhere!)
    //   tau_zz = (4/3) mu (b - a)
    //   div(tau)_r = (1/r) d(r tau_rr)/dr - tau_tt/r = 0  EXACTLY (including r_m = dr/2!)
    //   div(tau)_z = 0
    //   Phi = div(tau.u) = (4/3) mu (a - b)^2  EXACTLY!
    let a = 1.75;
    let b = -2.5;
    let expected_phi = (4.0 / 3.0) * MU * (a - b) * (a - b);

    let mesh = axisym_mesh_rz(16, 12, (0.0, 1.6), (0.0, 1.2), None, None);
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |r, z| ([a * r, b * z, 0.0], 300.0));
    assemble_axisym_viscous(
        &mesh,
        &mut state,
        None,
        &GAS,
        &VISC,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
    );

    let [nr, nz, _] = mesh.dims();
    for iz in 0..nz {
        for ir in 0..nr {
            let c = mesh.idx(ir, iz, 0);
            let rhs = state.rhs[c];
            assert!(
                rhs.rho_u.abs() < 1e-12,
                "cell ({ir},{iz}) hoop cancellation failed: rho_u={}",
                rhs.rho_u
            );
            assert!(
                rhs.rho_v.abs() < 1e-12,
                "cell ({ir},{iz}) axial momentum non-zero: rho_v={}",
                rhs.rho_v
            );
            assert!(
                rhs.rho_w.abs() < 1e-13,
                "cell ({ir},{iz}) azimuthal momentum non-zero: rho_w={}",
                rhs.rho_w
            );
            assert!(
                (rhs.rho_e - expected_phi).abs() < 1e-10,
                "cell ({ir},{iz}) dissipation mismatch: got {}, expected {}",
                rhs.rho_e,
                expected_phi
            );
        }
    }
}

#[test]
fn solid_body_rotation_zero_stress_right_at_axis() {
    // u_theta = omega * r => tau_r_theta = mu * (du_t/dr - u_t/r) = 0 identically.
    let omega = 3.5;
    let mesh = axisym_mesh_rz(12, 8, (0.0, 1.2), (0.0, 0.8), None, None);
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |r, _z| ([0.0, 0.0, omega * r], 300.0));
    assemble_axisym_viscous(
        &mesh,
        &mut state,
        None,
        &GAS,
        &VISC,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
    );
    let [nr, nz, _] = mesh.dims();
    for iz in 0..nz {
        for ir in 0..nr {
            let c = mesh.idx(ir, iz, 0);
            let rhs = state.rhs[c];
            assert!(rhs.rho_u.abs() < 1e-13);
            assert!(rhs.rho_v.abs() < 1e-13);
            assert!(rhs.rho_w.abs() < 1e-13, "solid-body swirl RHS={}", rhs.rho_w);
            assert!(rhs.rho_e.abs() < 1e-11, "solid-body energy RHS={}", rhs.rho_e);
        }
    }
}

#[test]
fn hagen_poiseuille_exact_to_machine_precision_including_axis_cell() {
    // u_z(r) = U_max * (1 - (r/R)^2) on r in [0, R]:
    //   tau_rz = -2 mu U_max r / R^2
    //   (1/r) d(r tau_rz)/dr = -4 mu U_max / R^2  (exact on uniform radial mesh!)
    let r_pipe = 0.5;
    let u_max = 10.0;
    let expected_rz = -4.0 * MU * u_max / (r_pipe * r_pipe);

    let mesh = axisym_mesh_rz(16, 6, (0.0, r_pipe), (0.0, 0.6), None, None);
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |r, _z| {
        let uz = u_max * (1.0 - (r / r_pipe).powi(2));
        ([0.0, uz, 0.0], 300.0)
    });
    assemble_axisym_viscous(
        &mesh,
        &mut state,
        None,
        &GAS,
        &VISC,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
    );

    let [nr, nz, _] = mesh.dims();
    for iz in 0..nz {
        for ir in 0..nr {
            let c = mesh.idx(ir, iz, 0);
            let got = state.rhs[c].rho_v;
            let rel = (got - expected_rz).abs() / expected_rz.abs();
            assert!(
                rel < 1e-12,
                "Hagen-Poiseuille cell ({ir},{iz}): got {got}, expected {expected_rz}, rel={rel}"
            );
        }
    }
}

#[test]
fn stretched_mesh_cylindrical_telescoping_conservation_sutherland() {
    // Smoothly stretched radial and axial edges on an annulus with Sutherland mu(T), k(T).
    // Verify sum_c V_cyl * R_{rho u_z} and sum_c V_cyl * R_{rho E} telescope
    // to the exact domain-boundary fluxes!
    let nr = 16;
    let nz = 12;
    let r_edges: Vec<f64> = (0..=nr)
        .map(|i| {
            let xi = i as f64 / nr as f64;
            0.25 + 0.75 * (1.0 - (-2.0 * xi).exp()) / (1.0 - (-2.0_f64).exp())
        })
        .collect();
    let z_edges: Vec<f64> = (0..=nz)
        .map(|j| {
            let eta = j as f64 / nz as f64;
            0.5 * (1.0 + (1.5 * (2.0 * eta - 1.0)).tanh() / 1.5_f64.tanh())
        })
        .collect();

    let mesh = axisym_mesh_rz(nr, nz, (0.25, 1.0), (0.0, 1.0), Some(r_edges), Some(z_edges));
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |r, z| {
        let u_r = 2.0 * (3.0 * r).sin() * (2.0 * z).cos();
        let u_z = 5.0 + 1.5 * (2.5 * r).cos() * (3.0 * z).sin();
        let u_t = 1.0 * r * (2.0 * z + 0.5).sin();
        let temp = 400.0 + 120.0 * (2.0 * r).sin() * (2.0 * z).cos();
        ([u_r, u_z, u_t], temp)
    });

    let mut ws = AxisymViscousWorkspace::default();
    assemble_axisym_viscous_with_workspace(
        &mesh,
        &mut state,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws,
    );

    // Sum V_cyl * rhs over all owned cells.
    let mut sum_mom_z = 0.0;
    let mut sum_energy = 0.0;
    for iz in 0..nz {
        let dz = ws.face_z[iz + 1] - ws.face_z[iz];
        for ir in 0..nr {
            let r_lo = ws.face_r[ir];
            let r_hi = ws.face_r[ir + 1];
            let r_m = 0.5 * (r_lo + r_hi);
            let dr = r_hi - r_lo;
            let v_cyl = r_m * dr * dz;
            let c = mesh.idx(ir, iz, 0);
            sum_mom_z += v_cyl * state.rhs[c].rho_v;
            sum_energy += v_cyl * state.rhs[c].rho_e;
        }
    }

    // Compute exact boundary-face integral from the same face-flux functions.
    let ng = mesh.n_ghost();
    let mut bnd_mom_z = 0.0;
    let mut bnd_energy = 0.0;
    // Radial boundaries: ir = 0 (lo) and ir = nr - 1 (hi).
    for iz in 0..nz {
        let dz = ws.face_z[iz + 1] - ws.face_z[iz];
        let rz = iz + ng;
        // r_min boundary (outward = -r)
        let rr0 = ng;
        let c_lo = mesh.idx_raw(rr0 - 1, rz, ng);
        let c_hi = mesh.idx_raw(rr0, rz, ng);
        let h = ws.coord_r[rr0] - ws.coord_r[rr0 - 1];
        let w_hi = (ws.face_r[0] - ws.coord_r[rr0 - 1]) / h;
        let f = axisym_radial_face_flux(&ws.sample(c_lo), &ws.sample(c_hi), h, w_hi, ws.face_r[0]);
        bnd_mom_z -= ws.face_r[0] * dz * f.tau_z;
        bnd_energy -= ws.face_r[0] * dz * f.energy;

        // r_max boundary (outward = +r)
        let rrn = nr - 1 + ng;
        let c_lo = mesh.idx_raw(rrn, rz, ng);
        let c_hi = mesh.idx_raw(rrn + 1, rz, ng);
        let h = ws.coord_r[rrn + 1] - ws.coord_r[rrn];
        let w_hi = (ws.face_r[nr] - ws.coord_r[rrn]) / h;
        let f = axisym_radial_face_flux(&ws.sample(c_lo), &ws.sample(c_hi), h, w_hi, ws.face_r[nr]);
        bnd_mom_z += ws.face_r[nr] * dz * f.tau_z;
        bnd_energy += ws.face_r[nr] * dz * f.energy;
    }
    // Axial boundaries: iz = 0 (lo) and iz = nz - 1 (hi).
    for ir in 0..nr {
        let r_lo = ws.face_r[ir];
        let r_hi = ws.face_r[ir + 1];
        let r_m = 0.5 * (r_lo + r_hi);
        let dr = r_hi - r_lo;
        let rr = ir + ng;

        let rz0 = ng;
        let c_lo = mesh.idx_raw(rr, rz0 - 1, ng);
        let c_hi = mesh.idx_raw(rr, rz0, ng);
        let h = ws.coord_z[rz0] - ws.coord_z[rz0 - 1];
        let w_hi = (ws.face_z[0] - ws.coord_z[rz0 - 1]) / h;
        let f = axisym_axial_face_flux(&ws.sample(c_lo), &ws.sample(c_hi), h, w_hi, r_m);
        bnd_mom_z -= r_m * dr * f.tau_z;
        bnd_energy -= r_m * dr * f.energy;

        let rzn = nz - 1 + ng;
        let c_lo = mesh.idx_raw(rr, rzn, ng);
        let c_hi = mesh.idx_raw(rr, rzn + 1, ng);
        let h = ws.coord_z[rzn + 1] - ws.coord_z[rzn];
        let w_hi = (ws.face_z[nz] - ws.coord_z[rzn]) / h;
        let f = axisym_axial_face_flux(&ws.sample(c_lo), &ws.sample(c_hi), h, w_hi, r_m);
        bnd_mom_z += r_m * dr * f.tau_z;
        bnd_energy += r_m * dr * f.energy;
    }

    let rel_z = (sum_mom_z - bnd_mom_z).abs() / bnd_mom_z.abs().max(1e-12);
    let rel_e = (sum_energy - bnd_energy).abs() / bnd_energy.abs().max(1e-12);
    assert!(rel_z < 1e-13, "axial momentum telescoping failed: rel={rel_z}");
    assert!(rel_e < 1e-13, "energy telescoping failed: rel={rel_e}");
}

#[test]
fn rz_xy_and_zr_xy_orientations_match() {
    let field = |r: f64, z: f64| {
        let u_r = 1.2 * r * (2.0 * z).cos();
        let u_z = 3.0 + 0.8 * r * r * (1.5 * z).sin();
        let u_t = 0.5 * r * (1.0 + z);
        let t = 350.0 + 50.0 * (r * r + 0.5 * z);
        ([u_r, u_z, u_t], t)
    };

    let m_rz = axisym_mesh_rz(10, 8, (0.0, 1.0), (0.0, 0.8), None, None);
    let m_zr = axisym_mesh_zr(8, 10, 0.0, 0.8, 0.0, 1.0);

    let mut s_rz = fill_state(&m_rz, AxisymAxes::RZ_XY, field);
    let mut s_zr = fill_state(&m_zr, AxisymAxes::ZR_XY, field);

    assemble_axisym_viscous(
        &m_rz,
        &mut s_rz,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        AxisymAxes::RZ_XY,
        SolidWallThermal::Adiabatic,
    );
    assemble_axisym_viscous(
        &m_zr,
        &mut s_zr,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        AxisymAxes::ZR_XY,
        SolidWallThermal::Adiabatic,
    );

    for iz in 0..8 {
        for ir in 0..10 {
            let a = s_rz.rhs[m_rz.idx(ir, iz, 0)];
            let b = s_zr.rhs[m_zr.idx(iz, ir, 0)];
            assert!((a.rho_u - b.rho_v).abs() < 1e-12, "radial mismatch at ({ir},{iz})");
            assert!((a.rho_v - b.rho_u).abs() < 1e-12, "axial mismatch at ({ir},{iz})");
            assert!((a.rho_w - b.rho_w).abs() < 1e-12, "azimuthal mismatch at ({ir},{iz})");
            assert!((a.rho_e - b.rho_e).abs() < 1e-10, "energy mismatch at ({ir},{iz})");
        }
    }
}

#[test]
fn workspace_reuse_is_allocation_free() {
    let mesh = axisym_mesh_rz(12, 10, (0.0, 1.2), (0.0, 1.0), None, None);
    let axes = AxisymAxes::RZ_XY;
    let mut state = fill_state(&mesh, axes, |r, z| ([r, 1.0 + z, 0.5 * r], 320.0 + 10.0 * r));
    let mut ws = AxisymViscousWorkspace::default();

    // First call sizes all SoA buffers.
    assemble_axisym_viscous_with_workspace(
        &mesh,
        &mut state,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws,
    );
    let ptrs_before = (
        ws.u_r.as_ptr(),
        ws.u_z.as_ptr(),
        ws.u_theta.as_ptr(),
        ws.temp.as_ptr(),
        ws.mu.as_ptr(),
        ws.kappa.as_ptr(),
        ws.du_r_dr.as_ptr(),
        ws.face_r.as_ptr(),
        ws.face_z.as_ptr(),
    );
    let caps_before = (ws.u_r.capacity(), ws.face_r.capacity(), ws.face_z.capacity());

    // Second call must reuse every buffer with zero reallocations.
    state.rhs.fill(ConsVar::ZERO);
    assemble_axisym_viscous_with_workspace(
        &mesh,
        &mut state,
        None,
        &GAS,
        &Viscosity::Sutherland,
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws,
    );
    let ptrs_after = (
        ws.u_r.as_ptr(),
        ws.u_z.as_ptr(),
        ws.u_theta.as_ptr(),
        ws.temp.as_ptr(),
        ws.mu.as_ptr(),
        ws.kappa.as_ptr(),
        ws.du_r_dr.as_ptr(),
        ws.face_r.as_ptr(),
        ws.face_z.as_ptr(),
    );
    let caps_after = (ws.u_r.capacity(), ws.face_r.capacity(), ws.face_z.capacity());

    assert_eq!(ptrs_before, ptrs_after, "SoA workspace reallocated on second call");
    assert_eq!(caps_before, caps_after, "SoA workspace capacity changed on second call");
}

#[test]
fn turbulent_axisym_viscous_matches_effective_viscosity_and_is_allocation_free() {
    use field_efvm_state::{EddyViscosity, TurbulentPrandtl, TurbulentTransport};

    let mesh = axisym_mesh_zr(8, 10, 0.0, 0.8, 0.0, 1.0);
    let axes = AxisymAxes::ZR_XY;
    let field = |r: f64, z: f64| {
        let u_r = 0.8 * r * (1.5 * z).cos();
        let u_z = 5.0 + 1.2 * r * r * (2.0 * z).sin();
        let u_t = 0.3 * r;
        let t = 310.0 + 40.0 * (r * r + 0.3 * z);
        ([u_r, u_z, u_t], t)
    };
    let mu_lam = 2.0e-5;
    let mu_t_val = 6.0e-5; // mu_eff = 4 * mu_lam

    let mut s_turb = fill_state(&mesh, axes, field);
    let mut s_ref = fill_state(&mesh, axes, field);
    let n = mesh.n_cells_total();
    let eddy = EddyViscosity { mu_t: vec![mu_t_val; n], k: vec![2.5; n] };
    let turb = TurbulentTransport { pr_t: TurbulentPrandtl(Prandtl::AIR.0), normal_stress: false };

    let mut ws_turb = AxisymViscousWorkspace::default();
    assemble_axisym_viscous_with_workspace_turb(
        &mesh,
        &mut s_turb,
        None,
        &eddy,
        &GAS,
        &Viscosity::Constant(mu_lam),
        Prandtl::AIR,
        turb,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws_turb,
    );
    let mut ws_ref = AxisymViscousWorkspace::default();
    assemble_axisym_viscous_with_workspace(
        &mesh,
        &mut s_ref,
        None,
        &GAS,
        &Viscosity::Constant(mu_lam + mu_t_val),
        Prandtl::AIR,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws_ref,
    );

    for iz in 0..8 {
        for ir in 0..10 {
            let c = mesh.idx(iz, ir, 0);
            let a = s_turb.rhs[c];
            let b = s_ref.rhs[c];
            assert!((a.rho_u - b.rho_u).abs() <= 1e-12 * b.rho_u.abs().max(1.0));
            assert!((a.rho_v - b.rho_v).abs() <= 1e-12 * b.rho_v.abs().max(1.0));
            assert!((a.rho_w - b.rho_w).abs() <= 1e-12 * b.rho_w.abs().max(1.0));
            assert!((a.rho_e - b.rho_e).abs() <= 1e-12 * b.rho_e.abs().max(1.0));
        }
    }

    // Allocation-free workspace reuse check on turbulent path.
    let ptrs_before = (ws_turb.mu.as_ptr(), ws_turb.kappa.as_ptr(), ws_turb.rho_k.as_ptr());
    let caps_before = (ws_turb.mu.capacity(), ws_turb.rho_k.capacity());
    s_turb.rhs.fill(ConsVar::ZERO);
    assemble_axisym_viscous_with_workspace_turb(
        &mesh,
        &mut s_turb,
        None,
        &eddy,
        &GAS,
        &Viscosity::Constant(mu_lam),
        Prandtl::AIR,
        turb,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws_turb,
    );
    assert_eq!((ws_turb.mu.as_ptr(), ws_turb.kappa.as_ptr(), ws_turb.rho_k.as_ptr()), ptrs_before);
    assert_eq!((ws_turb.mu.capacity(), ws_turb.rho_k.capacity()), caps_before);

    // Uniform rho*k with isotropic normal_stress = true must cancel radially (including axis row).
    let mut s_unif = fill_state(&mesh, axes, |_r, _z| ([0.0, 20.0, 0.0], 300.0));
    let turb_ns = TurbulentTransport { pr_t: TurbulentPrandtl::AIR, normal_stress: true };
    assemble_axisym_viscous_with_workspace_turb(
        &mesh,
        &mut s_unif,
        None,
        &eddy,
        &GAS,
        &Viscosity::Constant(mu_lam),
        Prandtl::AIR,
        turb_ns,
        axes,
        SolidWallThermal::Adiabatic,
        &mut ws_turb,
    );
    for iz in 0..8 {
        for ir in 0..10 {
            let c = mesh.idx(iz, ir, 0);
            let r = s_unif.rhs[c];
            assert!(r.rho_u.abs() < 1e-12, "uniform rho*k axial drift at ({iz},{ir}): {}", r.rho_u);
            assert!(r.rho_v.abs() < 1e-12, "uniform rho*k radial drift at ({iz},{ir}): {}", r.rho_v);
            assert!(r.rho_e.abs() < 1e-10, "uniform rho*k energy drift at ({iz},{ir}): {}", r.rho_e);
        }
    }
}
