//! Unit tests, MMS operator convergence tests, positivity stress tests, and
//! laminar bit-for-bit invariance tests for `field_efvm_turbulence`.

use std::f64::consts::PI;

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, IsothermalWall, Periodic, SlipWall};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_riemann::Hllc;
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar};
use field_core::{
    BoundarySide, FieldData, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh,
    UniformMesh, UniformMeshConfig,
};

use crate::*;

#[test]
fn sst_vm_and_2003m_constants_match_nasa_tmr() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let vm = SstConstants::for_variant(SstVariant::SstVm);
    assert_eq!(vm.sigma_k1, 0.85);
    assert_eq!(vm.sigma_k2, 1.0);
    assert_eq!(vm.sigma_w1, 0.5);
    assert_eq!(vm.sigma_w2, 0.856);
    assert_eq!(vm.beta1, 0.075);
    assert_eq!(vm.beta2, 0.0828);
    assert_eq!(vm.beta_star, 0.09);
    assert_eq!(vm.kappa, 0.41);
    assert_eq!(vm.a1, 0.31);
    assert!((vm.gamma1 - 0.5531666666666667).abs() < 1e-15);
    assert!((vm.gamma2 - 0.4403546666666667).abs() < 1e-15);
    assert_eq!(vm.cd_floor, 1e-20);
    assert_eq!(vm.prod_limiter_factor, 20.0);
    assert!(!vm.limit_omega_production);
    assert!(!vm.use_strain_in_mut);

    let v03 = SstConstants::for_variant(SstVariant::Sst2003m);
    assert!((v03.gamma1 - 5.0 / 9.0).abs() < 1e-15);
    assert_eq!(v03.gamma2, 0.44);
    assert_eq!(v03.cd_floor, 1e-10);
    assert_eq!(v03.prod_limiter_factor, 10.0);
    assert!(v03.limit_omega_production);
    assert!(v03.use_strain_in_mut);
}

#[test]
fn blending_limits_wall_and_free_shear() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let c = SstConstants::for_variant(SstVariant::SstVm);
    let comp = CompressibleExtensions::default();

    // Free shear (d = inf) => F1 = 0, F2 = 0, outer constants active.
    let free_inp = SstPointInput {
        rho: 1.2,
        mu: 1.8e-5,
        sound_speed: 340.0,
        k: 1.0,
        omega: 100.0,
        wall_dist: f64::INFINITY,
        grad_u: [[0.0, 50.0, 0.0], [0.0; 3], [0.0; 3]],
        grad_k_dot_grad_w: 10.0,
    };
    let out_free = evaluate_sst_point(&free_inp, &c, &comp);
    assert_eq!(out_free.f1, 0.0);
    assert_eq!(out_free.f2, 0.0);
    assert!((out_free.sigma_k - c.sigma_k2).abs() < 1e-15);
    assert!((out_free.beta - c.beta2).abs() < 1e-15);
    assert!((out_free.gamma - c.gamma2).abs() < 1e-15);
    // Eddy viscosity with F2=0 reduces to rho * k / omega.
    assert!((out_free.mu_t - 1.2 * 1.0 / 100.0).abs() < 1e-15);

    // Near wall (tiny d) => F1 -> 1, F2 -> 1, inner constants active.
    let wall_inp = SstPointInput {
        wall_dist: 1e-5,
        grad_k_dot_grad_w: 0.0,
        ..free_inp
    };
    let out_wall = evaluate_sst_point(&wall_inp, &c, &comp);
    assert!((out_wall.f1 - 1.0).abs() < 1e-12);
    assert!((out_wall.f2 - 1.0).abs() < 1e-12);
    assert!((out_wall.sigma_k - c.sigma_k1).abs() < 1e-12);
    assert!((out_wall.beta - c.beta1).abs() < 1e-12);
    // Bradshaw shear-stress limiter: a1 * omega = 31 < Omega * F2 = 50 => mu_t = rho * a1 * k / 50.
    let expected_mut = 1.2 * 0.31 * 1.0 / 50.0;
    assert!((out_wall.mu_t - expected_mut).abs() < 1e-14);
}

#[test]
fn compressible_extensions_off_by_default_and_wilcox_dilatation_works() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let cfg = SstConfig::default();
    assert!(!cfg.compressible.dilatation_dissipation);
    assert!(!cfg.compressible.isotropic_normal_stress);

    let c = SstConstants::for_variant(SstVariant::SstVm);
    // High turbulent Mach number: Mt^2 = 2*k/a^2 = 2*5000 / 100^2 = 1.0 > 0.25^2.
    let inp = SstPointInput {
        rho: 1.0,
        mu: 1.8e-5,
        sound_speed: 100.0,
        k: 5000.0,
        omega: 1000.0,
        wall_dist: f64::INFINITY,
        grad_u: [[0.0; 3]; 3],
        grad_k_dot_grad_w: 0.0,
    };
    let out_off = evaluate_sst_point(&inp, &c, &CompressibleExtensions::default());
    let out_on = evaluate_sst_point(
        &inp,
        &c,
        &CompressibleExtensions { dilatation_dissipation: true, isotropic_normal_stress: false },
    );
    assert_eq!(out_off.beta_star, 0.09);
    // F(Mt) = 1.0 - 0.0625 = 0.9375; beta* = 0.09 * (1 + 1.5 * 0.9375) = 0.2165625.
    let expected_bs = 0.09 * (1.0 + 1.5 * (1.0 - 0.0625));
    assert!((out_on.beta_star - expected_bs).abs() < 1e-14);
    assert!(out_on.d_rate_k > out_off.d_rate_k);
}

#[test]
fn spalding_wall_function_recovers_viscous_and_log_layers() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let kappa = 0.41;
    let b_log = 5.0;

    // Viscous sublayer: y+ = 1 => u+ = 1, Re_y = 1.
    let (u_p, y_p) = spalding_u_plus(1.0, kappa, b_log);
    assert!((u_p - 1.0).abs() < 1e-3, "u+={u_p}");
    assert!((y_p - 1.0).abs() < 1e-3, "y+={y_p}");

    // Log layer: y+ = 100 => Spalding exact identity and asymptotic log-law within 1%.
    let u_log_100 = 100.0_f64.ln() / kappa + b_log;
    let re_y = 100.0 * u_log_100;
    let (u_p2, y_p2) = spalding_u_plus(re_y, kappa, b_log);
    assert!((u_p2 * y_p2 - re_y).abs() / re_y < 1e-12);
    assert!((u_p2 - u_log_100).abs() / u_log_100 < 0.01, "u+={u_p2} vs {u_log_100}");

    // Deep log layer: y+ = 500 => Spalding agrees with pure log law to < 0.2%.
    let u_log_500 = 500.0_f64.ln() / kappa + b_log;
    let (u_p500, y_p500) = spalding_u_plus(500.0 * u_log_500, kappa, b_log);
    assert!((u_p500 - u_log_500).abs() / u_log_500 < 2e-3, "u+={u_p500} vs {u_log_500}");
    assert!((y_p500 - 500.0).abs() / 500.0 < 2e-3, "y+={y_p500}");

    // Full evaluate_wall_function recovers exact tau_w = rho * u_tau^2 for a Spalding profile.
    let rho = 1.2;
    let mu = 1.8e-5;
    let u_tau_true = 2.0;
    let d1 = y_p2 * mu / (rho * u_tau_true);
    let u_tan = u_tau_true * u_p2;
    let wf = evaluate_wall_function(rho, u_tan, mu, d1, 0.075, 0.09, kappa, b_log);
    let tau_true = rho * u_tau_true * u_tau_true;
    assert!((wf.tau_w - tau_true).abs() / tau_true < 1e-10, "tau_w={} vs {tau_true}", wf.tau_w);
    // Effective wall viscosity satisfies mu_eff_wall * u_tan / d1 == tau_w.
    assert!((wf.mu_eff_wall * u_tan / d1 - wf.tau_w).abs() / wf.tau_w < 1e-12);
}

/// Method of Manufactured Solutions (MMS) verification of the discrete SST
/// diffusive + production + destruction + cross-diffusion operator on a 2-D
/// periodic domain with smooth analytic fields `(u, v, k, omega)`.
///
/// With zero mean advection (`u_0 = 0`, purely shear-driven `u = u0 * sin(2 pi y)`
/// where `du/dx = 0`, `v = 0` so `div(rho u k) = rho u dk/dx` has an exact analytic
/// value too — here we set `u = 0, v = 0`? Even better: `u(y) = U0 * sin(2*pi*y)`
/// and `k(y), omega(y)` functions of `y` ONLY! Then `u * dk/dx = 0` identically,
/// `Omega = |du/dy| = 2*pi*U0*|cos(2*pi*y)|`, `grad_k . grad_w = dk/dy * dw/dy`,
/// and the entire diffusion + source operator is purely 2nd-order in `y`, giving
/// clean $O(h^2)$ convergence!).
#[test]
fn mms_sst_operator_converges_second_order() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(1.0e-2);
    let flux = Hllc;
    let cfg = SstConfig::default();
    let consts = SstConstants::for_variant(cfg.variant);
    let bcs = SstBoundaryRegistry::default()
        .with_axis(0, SstBc::Periodic)
        .with_axis(1, SstBc::Periodic)
        .with_axis(2, SstBc::Periodic);

    let rho0 = 1.2;
    let p0 = 101_325.0;
    let t0 = p0 / (rho0 * gas.r_gas);
    let u_amp = 5.0;
    let k0 = 2.0;
    let ka = 0.5;
    let w0 = 100.0;
    let wa = 20.0;
    let two_pi = 2.0 * PI;

    let mut errs_k = Vec::new();
    let mut errs_w = Vec::new();

    for &ny in &[16usize, 32, 64, 128] {
        let nx = 4usize;
        let nz = 1usize;
        let ng = 2usize;
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx,
            ny,
            nz,
            ng,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let n_tot = mesh.n_cells_total();
        let mut cfd = CfdState::default();
        cfd.resize(n_tot);
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let wdist = WallDistance { d: vec![f64::INFINITY; n_tot] };

        // Fill all cells (including ghosts) with exact periodic analytic field.
        for c in 0..n_tot {
            let y = mesh.cell_centroid(c)[1];
            let u_vel = u_amp * (two_pi * y).sin();
            let k_val = k0 + ka * (two_pi * y).cos();
            let w_val = w0 + wa * (two_pi * y).sin();
            cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho0, u_vel, 0.0, 0.0, p0, t0));
            sst.q[c] = SstVar::new(rho0 * k_val, rho0 * w_val);
            // Free shear (F2 = 0): exact mu_t = rho * k / omega.
            eddy.mu_t[c] = rho0 * k_val / w_val;
            eddy.k[c] = k_val;
        }

        assemble_sst_rhs(
            &mesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
        );

        // Compare net discrete residual `rhs - d_rate * q` against exact continuum PDE operator.
        let mut l2_k = 0.0;
        let mut l2_w = 0.0;
        let mut n_cnt = 0usize;
        let mu = visc.mu(t0);

        for j in 0..ny {
            let c = mesh.idx(1, j, 0);
            let y = mesh.cell_centroid(c)[1];
            let s = (two_pi * y).sin();
            let cs = (two_pi * y).cos();

            let k_val = k0 + ka * cs;
            let dk_dy = -ka * two_pi * s;
            let d2k_dy2 = -ka * two_pi * two_pi * cs;

            let w_val = w0 + wa * s;
            let dw_dy = wa * two_pi * cs;
            let d2w_dy2 = -wa * two_pi * two_pi * s;

            let du_dy = u_amp * two_pi * cs;
            let omega_mag = du_dy.abs();

            // Exact mu_t = rho0 * k / w and its derivative d(mu_t)/dy.
            let mut_val = rho0 * k_val / w_val;
            let dmut_dy = rho0 * (dk_dy * w_val - k_val * dw_dy) / (w_val * w_val);

            // Outer constants (d = inf => F1 = 0, F2 = 0).
            let gk = mu + consts.sigma_k2 * mut_val;
            let dgk_dy = consts.sigma_k2 * dmut_dy;
            let diff_k = dgk_dy * dk_dy + gk * d2k_dy2;

            let gw = mu + consts.sigma_w2 * mut_val;
            let dgw_dy = consts.sigma_w2 * dmut_dy;
            let diff_w = dgw_dy * dw_dy + gw * d2w_dy2;

            let p_k = (mut_val * omega_mag * omega_mag)
                .min(consts.prod_limiter_factor * consts.beta_star * rho0 * w_val * k_val);
            let exact_rk = diff_k + p_k - consts.beta_star * rho0 * w_val * k_val;

            let p_w = consts.gamma2 * rho0 * omega_mag * omega_mag;
            let cd = 2.0 * rho0 * consts.sigma_w2 * dk_dy * dw_dy / w_val;
            let exact_rw = diff_w + p_w - consts.beta2 * rho0 * w_val * w_val + cd;

            let num_rk = sst.rhs[c].rho_k - sst.d_rate_k[c] * sst.q[c].rho_k;
            let num_rw = sst.rhs[c].rho_omega - sst.d_rate_w[c] * sst.q[c].rho_omega;

            l2_k += (num_rk - exact_rk).powi(2);
            l2_w += (num_rw - exact_rw).powi(2);
            n_cnt += 1;
        }
        errs_k.push((l2_k / n_cnt as f64).sqrt());
        errs_w.push((l2_w / n_cnt as f64).sqrt());
    }

    // Check observed order of accuracy on the finest pair (64 -> 128).
    let order_k = (errs_k[2] / errs_k[3]).log2();
    let order_w = (errs_w[2] / errs_w[3]).log2();
    assert!(
        order_k > 1.95,
        "Expected ~2nd-order MMS convergence for k-equation, got {order_k:.3} (errs={errs_k:?})"
    );
    assert!(
        order_w > 1.95,
        "Expected ~2nd-order MMS convergence for omega-equation, got {order_w:.3} (errs={errs_w:?})"
    );
}

#[test]
fn positivity_preserved_under_stiff_destruction_and_shear() {
    let _guard = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let rho = 1.2;
    let p = 101_325.0;
    let t = p / (rho * gas.r_gas);
    let visc = Viscosity::Constant(1.8e-5);

    let mesh_cfg = UniformMeshConfig {
        nx: 4,
        ny: 8,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.04, 0.01, 0.01],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, IsothermalWall::stationary(t))
        .with(BoundarySide::YHi, IsothermalWall::moving(t, [100.0, 0.0, 0.0]));

    let sst_bcs = SstBoundaryRegistry::default()
        .with_axis(0, SstBc::Periodic)
        .with_axis(2, SstBc::Symmetry)
        .with(BoundarySide::YLo, SstBc::Wall)
        .with(BoundarySide::YHi, SstBc::Wall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |pos| {
            let u = 100.0 * (pos[1] / 0.01).clamp(0.0, 1.0);
            gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, t))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        // Extreme stiff initial omega = 1e10 and tiny k = 1e-12!
        .add_plugins(SstPlugin::<UniformMesh>::new(SstConfig::default(), 1e-12, 1e10, sst_bcs));
    app.add_resource(visc);
    app.prepare();

    for _ in 0..(50 * 3) {
        app.run();
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
    let cfg = SstConfig::default();

    for j in 0..8 {
        for i in 0..4 {
            let c = mesh.idx(i, j, 0);
            let r = cfd.u[c].rho;
            let k = sst.q[c].rho_k / r;
            let w = sst.q[c].rho_omega / r;
            assert!(k.is_finite() && k >= cfg.k_min, "non-positive k={k} at ({i},{j})");
            assert!(w.is_finite() && w >= cfg.omega_min, "non-positive w={w} at ({i},{j})");
            assert!(
                eddy.mu_t[c].is_finite() && eddy.mu_t[c] >= 0.0,
                "invalid mu_t={} at ({i},{j})",
                eddy.mu_t[c]
            );
        }
    }
}

#[test]
fn laminar_default_is_bit_for_bit_unchanged() {
    let _guard = cfd_test_harness::serialize_mpi();
    let run_laminar = || -> Vec<u64> {
        let gas = IdealGas::air();
        let rho = 1.2;
        let p = 101_325.0;
        let t = p / (rho * gas.r_gas);
        let mesh_cfg = UniformMeshConfig {
            nx: 4,
            ny: 8,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.04, 0.01, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with_axis(2, SlipWall)
            .with(BoundarySide::YLo, IsothermalWall::stationary(t))
            .with(BoundarySide::YHi, IsothermalWall::moving(t, [50.0, 0.0, 0.0]));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
            .add_plugins(CfdStatePlugin::new(move |_| {
                gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t))
            }))
            .add_plugins(IdealGasPlugin)
            .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                viscous: true,
                fixed_dt: None,
            }));
        app.add_resource(Viscosity::Constant(1.8e-3));
        app.add_resource(Prandtl::AIR);
        app.prepare();

        // Confirm EddyViscosity is NOT registered in a laminar app.
        assert!(app.get_resource_ref::<FieldRegistry>().unwrap().get::<EddyViscosity>().is_none());

        for _ in 0..30 {
            app.run();
        }
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let cfd = reg.expect::<CfdState>("CfdState");
        cfd.u
            .iter()
            .flat_map(|u| [u.rho.to_bits(), u.rho_u.to_bits(), u.rho_v.to_bits(), u.rho_e.to_bits()])
            .collect()
    };

    let a = run_laminar();
    let b = run_laminar();
    assert_eq!(a, b);
}

/// Verify that the wall-function `k`-production blend replaces only the Pass 1
/// production term `p_k` and does not scale away advection/diffusion fluxes
/// accumulated on earlier axes (`axis < wall_axis`).
///
/// Evaluates the exact same physical near-wall state (with `y+ > 50`, so
/// `blend ≈ 1`, and non-zero tangential advection/diffusion of `k`) under four
/// axis orientations: `(wall=XLo, flow=Y)`, `(wall=YLo, flow=X)`,
/// `(wall=YLo, flow=Z)`, and `(wall=ZLo, flow=X)`. All four must produce
/// identical `rhs.rho_k` (and `rhs.rho_omega`) at every first-off-wall cell.
#[test]
fn wall_function_k_flux_invariant_to_wall_axis_orientation() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(1.8e-5);
    let flux = Hllc;
    let cfg = SstConfig {
        wall_treatment: WallTreatment::standard_wall_function(),
        ..SstConfig::default()
    };
    let consts = SstConstants::for_variant(cfg.variant);

    let rho0 = 1.2;
    let p0 = 101_325.0;
    let t0 = p0 / (rho0 * gas.r_gas);
    let n_wall = 4usize;
    let n_flow = 4usize;
    let l_wall = 0.008; // d1 = 0.001 m => y+ ~ 150 at u_tan ~ 42.5 m/s
    let l_flow = 0.04;
    let l_span = 0.01;
    let two_pi = 2.0 * PI;

    // Sanity check that the first-cell state is well inside the log layer (blend ≈ 1).
    let d1 = 0.5 * (l_wall / n_wall as f64);
    let u_first = 40.0 * (1.0 + 0.5 * (d1 / l_wall));
    let wf_check = evaluate_wall_function(
        rho0,
        u_first,
        visc.mu(t0),
        d1,
        consts.beta1,
        consts.beta_star,
        consts.kappa,
        5.0,
    );
    assert!(
        wf_check.y_plus > 50.0,
        "Test requires log-layer y+ > 50 so blend ~ 1, got y+ = {}",
        wf_check.y_plus
    );

    let run_orientation = |wall_axis: usize, flow_axis: usize, span_axis: usize| -> Vec<(f64, f64)> {
        let mut dims = [1usize; 3];
        dims[wall_axis] = n_wall;
        dims[flow_axis] = n_flow;
        dims[span_axis] = 1;

        let mut hi = [0.0f64; 3];
        hi[wall_axis] = l_wall;
        hi[flow_axis] = l_flow;
        hi[span_axis] = l_span;

        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: dims[0],
            ny: dims[1],
            nz: dims[2],
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: hi,
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });

        let wall_lo = match wall_axis {
            0 => BoundarySide::XLo,
            1 => BoundarySide::YLo,
            _ => BoundarySide::ZLo,
        };
        let wall_hi = match wall_axis {
            0 => BoundarySide::XHi,
            1 => BoundarySide::YHi,
            _ => BoundarySide::ZHi,
        };
        let bcs = SstBoundaryRegistry::default()
            .with(wall_lo, SstBc::Wall)
            .with(wall_hi, SstBc::Outflow)
            .with_axis(flow_axis, SstBc::Periodic)
            .with_axis(span_axis, SstBc::Symmetry);

        let n_tot = mesh.n_cells_total();
        let mut cfd = CfdState::default();
        cfd.resize(n_tot);
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let mut wdist = WallDistance { d: vec![0.0; n_tot] };

        for c in 0..n_tot {
            let pos = mesh.cell_centroid(c);
            let s_wall = pos[wall_axis];
            let s_flow = pos[flow_axis];

            let mut vel = [0.0f64; 3];
            vel[flow_axis] = 40.0 * (1.0 + 0.5 * (s_wall / l_wall));
            let k_val = 2.0 + 0.8 * (two_pi * s_flow / l_flow).sin() + 0.3 * (s_wall / l_wall);
            let w_val = 500.0 + 100.0 * (two_pi * s_flow / l_flow).cos();

            cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho0, vel[0], vel[1], vel[2], p0, t0));
            sst.q[c] = SstVar::new(rho0 * k_val, rho0 * w_val);
            eddy.mu_t[c] = rho0 * k_val / w_val;
            eddy.k[c] = k_val;
            wdist.d[c] = s_wall.max(1e-12);
        }

        assemble_sst_rhs(
            &mesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
        );

        let mut out = Vec::with_capacity(n_flow);
        for i_flow in 0..n_flow {
            let mut idx = [0usize; 3];
            idx[wall_axis] = 0;
            idx[flow_axis] = i_flow;
            idx[span_axis] = 0;
            let c = mesh.idx(idx[0], idx[1], idx[2]);
            out.push((sst.rhs[c].rho_k, sst.rhs[c].rho_omega));
        }
        out
    };

    let ref_xlo_flow_y = run_orientation(0, 1, 2);
    let ylo_flow_x = run_orientation(1, 0, 2);
    let ylo_flow_z = run_orientation(1, 2, 0);
    let zlo_flow_x = run_orientation(2, 0, 1);

    // Ensure tangential advection/diffusion fluxes are genuinely non-zero (non-vacuous test).
    let k_min_rhs = ref_xlo_flow_y.iter().map(|v| v.0).fold(f64::INFINITY, f64::min);
    let k_max_rhs = ref_xlo_flow_y.iter().map(|v| v.0).fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (k_max_rhs - k_min_rhs) > 1.0,
        "Expected significant tangential k-flux variation across flow cells, got [{k_min_rhs}, {k_max_rhs}]"
    );

    for (label, res) in [
        ("YLo wall / X flow", &ylo_flow_x),
        ("YLo wall / Z flow", &ylo_flow_z),
        ("ZLo wall / X flow", &zlo_flow_x),
    ] {
        for i in 0..n_flow {
            let (rk_ref, rw_ref) = ref_xlo_flow_y[i];
            let (rk, rw) = res[i];
            let rel_k = (rk - rk_ref).abs() / rk_ref.abs().max(1.0);
            let rel_w = (rw - rw_ref).abs() / rw_ref.abs().max(1.0);
            assert!(
                rel_k < 1e-12,
                "{label} cell {i}: rho_k RHS mismatch {rk} vs ref {rk_ref} (rel={rel_k:.3e})"
            );
            assert!(
                rel_w < 1e-12,
                "{label} cell {i}: rho_omega RHS mismatch {rw} vs ref {rw_ref} (rel={rel_w:.3e})"
            );
        }
    }
}

#[test]
fn pope_correction_default_disabled_and_bitwise_unchanged() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let cfg = SstConfig::default();
    assert!(!cfg.pope_round_jet, "Pope round-jet correction must be disabled by default");

    let c = SstConstants::for_variant(SstVariant::SstVm);
    let comp = CompressibleExtensions::default();
    // 3-D round-jet velocity gradient with nonzero vortex stretching.
    let grad_u = [
        [-2.0, -40.0, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let inp = SstPointInput {
        rho: 1.2,
        mu: 1.8e-5,
        sound_speed: 340.0,
        k: 4.0,
        omega: 200.0,
        wall_dist: f64::INFINITY,
        grad_u,
        grad_k_dot_grad_w: 5.0,
    };

    let out_base = evaluate_sst_point(&inp, &c, &comp);
    let out_off = evaluate_sst_point_with_pope(&inp, &c, &comp, false);
    assert_eq!(out_base.beta.to_bits(), out_off.beta.to_bits());
    assert_eq!(out_base.d_rate_w.to_bits(), out_off.d_rate_w.to_bits());
    assert_eq!(out_base.source_w.to_bits(), out_off.source_w.to_bits());
    assert_eq!(out_base.mu_t.to_bits(), out_off.mu_t.to_bits());
    assert_eq!(out_base.beta.to_bits(), c.beta2.to_bits());
}

#[test]
fn pope_correction_zero_effect_in_2d_planar_shear() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let c = SstConstants::for_variant(SstVariant::SstVm);
    let comp = CompressibleExtensions::default();

    // Test incompressible and strongly compressible 2-D planar shear in all three planes.
    let planar_grads: [(&str, [[f64; 3]; 3]); 5] = [
        ("xy incompressible", [[0.0, 60.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
        ("xy compressible", [[-15.0, 60.0, 0.0], [10.0, 35.0, 0.0], [0.0, 0.0, 0.0]]),
        ("xz compressible", [[12.0, 0.0, -45.0], [0.0, 0.0, 0.0], [8.0, 0.0, 22.0]]),
        ("yz compressible", [[0.0, 0.0, 0.0], [0.0, -7.0, 50.0], [0.0, -12.0, 19.0]]),
        ("xy strained shear", [[5.0, 80.0, 0.0], [-3.0, -5.0, 0.0], [0.0, 0.0, 0.0]]),
    ];

    for (label, grad_u) in planar_grads {
        let chi = pope_vortex_stretching_invariant(&grad_u, c.beta_star, 150.0);
        assert!(chi.abs() < 1e-14, "{label}: expected chi == 0, got {chi:.3e}");
        assert!((pope_beta2_effective(c.beta2, c.beta_star, chi) - c.beta2).abs() < 1e-15);

        let inp = SstPointInput {
            rho: 1.2,
            mu: 1.8e-5,
            sound_speed: 340.0,
            k: 2.5,
            omega: 150.0,
            wall_dist: f64::INFINITY,
            grad_u,
            grad_k_dot_grad_w: 12.0,
        };
        let out_off = evaluate_sst_point_with_pope(&inp, &c, &comp, false);
        let out_on = evaluate_sst_point_with_pope(&inp, &c, &comp, true);
        assert!(
            (out_on.beta - out_off.beta).abs() < 1e-15,
            "{label}: beta changed from {} to {}",
            out_off.beta,
            out_on.beta
        );
        assert!(
            (out_on.d_rate_w - out_off.d_rate_w).abs() < 1e-14,
            "{label}: d_rate_w changed from {} to {}",
            out_off.d_rate_w,
            out_on.d_rate_w
        );
        assert!(
            (out_on.source_w - out_off.source_w).abs() < 1e-12,
            "{label}: source_w changed from {} to {}",
            out_off.source_w,
            out_on.source_w
        );
    }
}

#[test]
fn pope_correction_reduces_beta2_in_axisymmetric_and_3d_round_jet() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let c = SstConstants::for_variant(SstVariant::SstVm);
    let comp = CompressibleExtensions::default();

    // Axisymmetric round-jet shear layer velocity gradient in (z, r, theta):
    // du_z/dz = -10, du_z/dr = -120, du_r/dz = 2, du_r/dr = 4, u_r/r = 6.
    // Analytical: w_zr = 0.5 * (-120 - 2) = -61, S_theta_theta = u_r/r = 6.
    // W_ij W_jk S_hat_ki = w_zr^2 * (u_r / r) = 3721 * 6 = 22326.
    let duz_dr: f64 = -120.0;
    let dur_dz: f64 = 2.0;
    let ur_over_r: f64 = 6.0;
    let grad_cyl = [
        [-10.0, duz_dr, 0.0],
        [dur_dz, 4.0, 0.0],
        [0.0, 0.0, ur_over_r],
    ];
    let omega = 600.0;
    let w_zr = 0.5 * (duz_dr - dur_dz);
    let expected_chi = (w_zr * w_zr * ur_over_r) / (c.beta_star * omega).powi(3);
    let expected_beta2 = (c.beta2 - c.beta_star * POPE_C_EPS3 * expected_chi).max(0.5 * c.beta2);

    let chi = pope_vortex_stretching_invariant(&grad_cyl, c.beta_star, omega);
    assert!(
        (chi - expected_chi).abs() / expected_chi < 1e-14,
        "chi mismatch: got {chi}, expected {expected_chi}"
    );
    assert!(
        expected_beta2 < c.beta2 && expected_beta2 >= 0.5 * c.beta2,
        "expected_beta2={expected_beta2}"
    );

    let inp = SstPointInput {
        rho: 1.2,
        mu: 1.8e-5,
        sound_speed: 340.0,
        k: 5.0,
        omega,
        wall_dist: f64::INFINITY,
        grad_u: grad_cyl,
        grad_k_dot_grad_w: 0.0,
    };
    let out_off = evaluate_sst_point_with_pope(&inp, &c, &comp, false);
    let out_on = evaluate_sst_point_with_pope(&inp, &c, &comp, true);

    assert!((out_off.beta - c.beta2).abs() < 1e-15);
    assert!(
        (out_on.beta - expected_beta2).abs() < 1e-15,
        "beta_2 reduction mismatch: got {}, expected {expected_beta2}",
        out_on.beta
    );
    assert!(out_on.beta < out_off.beta, "Pope correction must reduce beta_2 in round jets");
    assert!(
        out_on.d_rate_w < out_off.d_rate_w,
        "Reduced beta_2 must reduce omega destruction rate"
    );

    // Coordinate-frame invariance: rotate grad_cyl into 3-D Cartesian (x, y, z)
    // by azimuthal angle theta around the jet axis x: G_cart = R G_cyl R^T.
    for &theta in &[0.0_f64, PI / 6.0, PI / 4.0, PI / 3.0, 2.0 * PI / 3.0] {
        let ct = theta.cos();
        let st = theta.sin();
        let r = [[1.0, 0.0, 0.0], [0.0, ct, -st], [0.0, st, ct]];
        let mut rg = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for m in 0..3 {
                    rg[i][j] += r[i][m] * grad_cyl[m][j];
                }
            }
        }
        let mut g_cart = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for m in 0..3 {
                    g_cart[i][j] += rg[i][m] * r[j][m];
                }
            }
        }
        let chi_rot = pope_vortex_stretching_invariant(&g_cart, c.beta_star, omega);
        assert!(
            (chi_rot - expected_chi).abs() / expected_chi < 1e-13,
            "theta={theta}: chi_rot={chi_rot} vs expected={expected_chi}"
        );
        let inp_rot = SstPointInput { grad_u: g_cart, ..inp };
        let out_rot = evaluate_sst_point_with_pope(&inp_rot, &c, &comp, true);
        assert!(
            (out_rot.beta - expected_beta2).abs() < 1e-14,
            "theta={theta}: beta={}",
            out_rot.beta
        );
    }

    // Near a solid wall (F1 -> 1), Pope modifies only the outer beta_2 branch so beta -> beta_1.
    let inp_wall = SstPointInput { wall_dist: 1e-5, ..inp };
    let out_wall = evaluate_sst_point_with_pope(&inp_wall, &c, &comp, true);
    assert!((out_wall.f1 - 1.0).abs() < 1e-12);
    assert!(
        (out_wall.beta - c.beta1).abs() < 1e-12,
        "near-wall beta should stay beta_1={}, got {}",
        c.beta1,
        out_wall.beta
    );
}

#[test]
fn pope_correction_systems_3d_round_jet_reduces_omega_destruction() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(1.8e-5);
    let flux = Hllc;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 6,
        nz: 6,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.4, 0.6, 0.6],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let bcs = SstBoundaryRegistry::default();
    let n_tot = mesh.n_cells_total();
    let rho0 = 1.2;
    let p0 = 101_325.0;
    let t0 = p0 / (rho0 * gas.r_gas);

    let run_rhs = |pope: bool| -> (Vec<f64>, Vec<f64>) {
        let mut cfd = CfdState::default();
        cfd.resize(n_tot);
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let wdist = WallDistance { d: vec![f64::INFINITY; n_tot] };

        // Smooth 3-D axisymmetric round-jet velocity field:
        // u_x = U0 * exp(-r^2 / R^2), u_y = alpha * y, u_z = alpha * z (outward radial spreading).
        for c in 0..n_tot {
            let [x, y, z] = mesh.cell_centroid(c);
            let r2 = y * y + z * z;
            let ux = 50.0 * (-r2 / (0.25 * 0.25)).exp() * (1.0 - 0.1 * x);
            let uy = 8.0 * y;
            let uz = 8.0 * z;
            let k_val = 2.0;
            let w_val = 200.0;
            cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho0, ux, uy, uz, p0, t0));
            sst.q[c] = SstVar::new(rho0 * k_val, rho0 * w_val);
            eddy.mu_t[c] = rho0 * k_val / w_val;
            eddy.k[c] = k_val;
        }

        let cfg = SstConfig { pope_round_jet: pope, ..SstConfig::default() };
        assemble_sst_rhs(
            &mesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
        );
        (sst.d_rate_k, sst.d_rate_w)
    };

    let (dk_off, dw_off) = run_rhs(false);
    let (dk_on, dw_on) = run_rhs(true);

    let mut reduced_count = 0usize;
    for k in 0..6 {
        for j in 0..6 {
            for i in 0..4 {
                let c = mesh.idx(i, j, k);
                assert_eq!(dk_on[c].to_bits(), dk_off[c].to_bits(), "d_rate_k must be unchanged");
                assert!(dw_on[c] <= dw_off[c] + 1e-14, "d_rate_w must not increase");
                if dw_on[c] < dw_off[c] * 0.99 {
                    reduced_count += 1;
                }
            }
        }
    }
    assert!(
        reduced_count > 0,
        "Expected Pope correction to reduce d_rate_w in 3-D round-jet shear cells"
    );
}

#[test]
fn negative_cross_diffusion_folded_into_point_implicit_sink() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let c = SstConstants::for_variant(SstVariant::SstVm);
    let comp = CompressibleExtensions::default();

    let rho = 1.2;
    let k = 2.0;
    let omega = 100.0;
    let inp = SstPointInput {
        rho,
        mu: 1.8e-5,
        sound_speed: 340.0,
        k,
        omega,
        wall_dist: f64::INFINITY, // F1 = 0 => full outer cross-diffusion
        grad_u: [[0.0, 40.0, 0.0], [0.0; 3], [0.0; 3]],
        grad_k_dot_grad_w: -1.0e10, // strongly opposing gradients at a sharp interface
    };
    let out = evaluate_sst_point(&inp, &c, &comp);

    assert!(out.cd_term < -1.0e8, "expected large negative cd_term, got {}", out.cd_term);
    // Negative cross-diffusion must NOT appear in explicit s_w_pos; it must be folded into d_rate_w.
    assert_eq!(out.s_w_pos, out.p_w, "negative CD_kw leaked into s_w_pos");
    let expected_d_rate_w = out.beta * omega + (-out.cd_term) / (rho * omega);
    assert!(
        (out.d_rate_w - expected_d_rate_w).abs() / expected_d_rate_w < 1e-14,
        "d_rate_w={} vs expected={expected_d_rate_w}",
        out.d_rate_w
    );
    // Exact net source identity: s_w_pos - d_rate_w * (rho * omega) == source_w.
    let net_w = out.s_w_pos - out.d_rate_w * (rho * omega);
    assert!(
        (net_w - out.source_w).abs() / out.source_w.abs().max(1.0) < 1e-14,
        "net source mismatch: {net_w} vs {}",
        out.source_w
    );
}

#[test]
fn sharp_interface_omega_positivity_and_bounded_mut_ratio() {
    let _guard = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let rho = 1.2;
    let p = 101_325.0;
    let t = p / (rho * gas.r_gas);
    let mu = 1.8e-5;
    let visc = Viscosity::Constant(mu);

    // Sharp 1-cell interface at x = 0.0008 m (dx = 1e-4 m) with opposing k and omega jumps:
    //   left  (free-shear side): k = 10.0, omega = 100.0 (mu_t/mu ~ 6.67e3)
    //   right (damped/porous):   k = 1e-6, omega = 1e6   (mu_t/mu ~ 6.67e-8)
    // With explicit face diffusion this acoustic-scale dt = 1e-7 s drives q_fe_w < 0,
    // collapsing omega to omega_min = 1e-10 and blowing up mu_t/mu -> 1e13+.
    let mesh_cfg = UniformMeshConfig {
        nx: 16,
        ny: 4,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.0016, 0.0004, 0.0001],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, Periodic)
        .with_axis(2, SlipWall);

    let sst_bcs = SstBoundaryRegistry::default()
        .with_axis(0, SstBc::Symmetry)
        .with_axis(1, SstBc::Periodic)
        .with_axis(2, SstBc::Symmetry);

    let cfg = SstConfig::default();
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| {
            gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: Some(1.0e-7),
        }))
        .add_plugins(
            SstPlugin::<UniformMesh>::with_init_fn(
                cfg,
                |pos| {
                    if pos[0] < 0.0008 {
                        (10.0, 100.0)
                    } else {
                        (1.0e-6, 1.0e6)
                    }
                },
                sst_bcs,
            )
            .with_wall_distance(WallDistanceSpec::None),
        );
    app.add_resource(visc);
    app.prepare();

    let mut min_omega = f64::INFINITY;
    let mut max_mut_ratio = 0.0f64;

    // Check every RK3 substage so even a single-stage collapse cannot hide.
    for sub in 0..(100 * 3) {
        app.run();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let cfd = reg.expect::<CfdState>("CfdState");
        let sst = reg.expect::<SstState>("SstState");
        let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
        for j in 0..4 {
            for i in 0..16 {
                let c = mesh.idx(i, j, 0);
                let r = cfd.u[c].rho;
                let k = sst.q[c].rho_k / r;
                let w = sst.q[c].rho_omega / r;
                let mut_ratio = eddy.mu_t[c] / mu;
                assert!(k.is_finite() && k >= cfg.k_min, "sub={sub} ({i},{j}): invalid k={k}");
                assert!(
                    w.is_finite() && w > 1.0,
                    "sub={sub} ({i},{j}): omega collapsed to {w:.3e} (omega_min={:.1e})",
                    cfg.omega_min
                );
                assert!(
                    mut_ratio.is_finite() && mut_ratio < 1.0e6,
                    "sub={sub} ({i},{j}): mu_t/mu blew up to {mut_ratio:.3e}"
                );
                min_omega = min_omega.min(w);
                max_mut_ratio = max_mut_ratio.max(mut_ratio);
            }
        }
    }

    assert!(min_omega > 1.0, "expected min_omega > 1.0, got {min_omega:.3e}");
    assert!(max_mut_ratio < 1.0e5, "expected bounded mu_t/mu, got {max_mut_ratio:.3e}");
}

#[test]
fn sst_update_system_folds_negative_explicit_rhs_point_implicitly() {
    let _guard = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let rho = 1.2;
    let p = 101_325.0;
    let t = p / (rho * gas.r_gas);
    let cfg = SstConfig::default();

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 2,
        ny: 2,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.02, 0.02, 0.01],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let n_tot = mesh.n_cells_total();
    let mut cfd = CfdState::default();
    cfd.resize(n_tot);
    let mut sst = SstState::default();
    sst.resize(n_tot);

    let k0 = 1.0;
    let w0 = 100.0;
    let dt = 1.0e-3;
    for c in 0..n_tot {
        cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t));
        sst.q[c] = SstVar::new(rho * k0, rho * w0);
        // Inject a stiff negative explicit RHS that would drive q + dt * rhs = -99 * q < 0
        // if not folded point-implicitly into d_rate.
        sst.rhs[c] = SstVar::new(-100.0 * rho * k0 / dt, -100.0 * rho * w0 / dt);
        sst.d_rate_k[c] = 10.0;
        sst.d_rate_w[c] = 20.0;
    }

    let mut reg = FieldRegistry::new();
    reg.register(cfd);
    reg.register(sst);

    let mut app = App::new();
    app.add_resource(mesh);
    app.add_resource(reg);
    app.add_resource(field_efvm_solver::TimeIntegratorResource(Arc::new(field_efvm_solver::EulerIntegrator)));
    app.add_resource(field_efvm_solver::SolverState { dt, ..Default::default() });
    app.add_resource(cfg);
    app.add_resource(SstIntegratorStage::default());
    app.add_update_system(sst_update_system::<UniformMesh>, field_core::MeshScheduleSet::PostUpdate);
    app.prepare();
    app.run();

    let mesh_ref = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg_ref = app.get_resource_ref::<FieldRegistry>().unwrap();
    let sst_ref = reg_ref.expect::<SstState>("SstState");
    let c = mesh_ref.idx(0, 0, 0);
    let k_new = sst_ref.q[c].rho_k / rho;
    let w_new = sst_ref.q[c].rho_omega / rho;

    // Exact Patankar formula: q_fe = q / (1 + dt * (d_rate + 100 / dt)) = q / (101 + dt * d_rate).
    let expected_k = k0 / (101.0 + dt * 10.0);
    let expected_w = w0 / (101.0 + dt * 20.0);
    assert!(
        (k_new - expected_k).abs() / expected_k < 1e-12,
        "k_new={k_new:.6e} vs expected={expected_k:.6e}"
    );
    assert!(
        (w_new - expected_w).abs() / expected_w < 1e-12,
        "w_new={w_new:.6e} vs expected={expected_w:.6e}"
    );
    assert!(w_new > 0.5, "omega collapsed toward omega_min: w_new={w_new:.3e}");
}

#[test]
fn cylindrical_hoop_strain_rate_and_vorticity_exact() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_state::ConsVar;
    let gas = IdealGas::air();
    let rho = 1.2;
    let p = 101_325.0;
    let t = p / (rho * gas.r_gas);

    // Analytic axisymmetric velocity field:
    //   u_z(z, r)     = 3.0 * z + 5.0 * r
    //   u_r(z, r)     = 2.0 * r
    //   u_theta(z, r) = 4.0 * r + 1.5 * r^2
    // Exact cylindrical velocity-gradient entries:
    //   du_z/dz = 3, du_z/dr = 5, du_r/dz = 0, du_r/dr = 2, u_r/r = 2,
    //   du_t/dz = 0, du_t/dr = 4 + 3r, u_t/r = 4 + 1.5r
    //   => S_zz = 3, S_rr = 2, S_tt = 2, S_zr = 2.5, S_rt = 0.75 * r
    //   => W_zr = 2.5, W_rt = -(4 + 2.25 * r)
    let eval_field = |axes: AxisymAxes| -> (f64, f64, f64) {
        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 6,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.6, 0.6, 0.1],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let n_tot = mesh.n_cells_total();
        let mut u = vec![ConsVar::ZERO; n_tot];
        for (c, uc) in u.iter_mut().enumerate() {
            let pos = mesh.cell_centroid(c);
            let z = pos[axes.axial_axis];
            let r = pos[axes.radial_axis];
            let uz = 3.0 * z + 5.0 * r;
            let ur = 2.0 * r;
            let ut = 4.0 * r + 1.5 * r * r;
            let mut vel = [0.0; 3];
            vel[axes.axial_axis] = uz;
            vel[axes.radial_axis] = ur;
            vel[axes.azimuthal_axis()] = ut;
            *uc = gas.prim_to_cons(&PrimVar::new(rho, vel[0], vel[1], vel[2], p, t));
        }

        let mut ws = SstWorkspace::default();
        ws.populate_coords(&mesh, Some(axes));

        // Sample interior cell at (iz = 2, ir = 2) -> z = 0.25, r = 0.25.
        let mut raw = [1usize; 3];
        raw[axes.axial_axis] = 3;
        raw[axes.radial_axis] = 3;
        let grad = cell_grad_u_axisym(&mesh, &u, &ws.coord, raw, axes);
        let r_c = ws.coord[axes.radial_axis][3];

        // Check hoop-strain entry directly.
        assert!(
            (grad[axes.azimuthal_axis()][axes.azimuthal_axis()] - 2.0).abs() < 1e-13,
            "hoop strain u_r/r mismatch: got {}",
            grad[axes.azimuthal_axis()][axes.azimuthal_axis()]
        );
        assert!(
            (grad[axes.radial_axis][axes.azimuthal_axis()] + (4.0 + 1.5 * r_c)).abs() < 1e-13,
            "swirl metric -u_theta/r mismatch"
        );

        let (s_mag, w_mag) = strain_and_vorticity(&grad);
        let s_exact = (2.0 * (9.0 + 4.0 + 4.0 + 2.0 * 6.25 + 2.0 * (0.75 * r_c).powi(2))).sqrt();
        let w_exact = (2.0 * (2.0 * 6.25 + 2.0 * (4.0 + 2.25 * r_c).powi(2))).sqrt();
        assert!(
            (s_mag - s_exact).abs() / s_exact < 1e-12,
            "cylindrical S mismatch ({axes:?}): got {s_mag} vs {s_exact}"
        );
        assert!(
            (w_mag - w_exact).abs() / w_exact < 1e-12,
            "cylindrical Omega mismatch ({axes:?}): got {w_mag} vs {w_exact}"
        );
        let chi = pope_vortex_stretching_invariant(&grad, 0.09, 50.0);
        (s_mag, w_mag, chi)
    };

    let (s_zr, w_zr, chi_zr) = eval_field(AxisymAxes::ZR_XY);
    let (s_rz, w_rz, chi_rz) = eval_field(AxisymAxes::RZ_XY);
    assert!((s_zr - s_rz).abs() < 1e-13, "ZR_XY vs RZ_XY strain mismatch");
    assert!((w_zr - w_rz).abs() < 1e-13, "ZR_XY vs RZ_XY vorticity mismatch");
    assert!((chi_zr - chi_rz).abs() < 1e-13, "ZR_XY vs RZ_XY Pope chi mismatch");

    // Solid-body rotation (u_theta = Omega_0 * r, u_r = u_z = 0) must have S == 0, Omega == 2 |Omega_0|.
    let cfg = UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.4, 0.4, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let mesh = UniformMesh::from_config(&cfg);
    let mut u_rot = vec![ConsVar::ZERO; mesh.n_cells_total()];
    let omega_0 = 7.5;
    for (c, uc) in u_rot.iter_mut().enumerate() {
        let r = mesh.cell_centroid(c)[1];
        *uc = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, omega_0 * r, p, t));
    }
    let mut ws = SstWorkspace::default();
    ws.populate_coords(&mesh, Some(AxisymAxes::ZR_XY));
    let grad_rot = cell_grad_u_axisym(&mesh, &u_rot, &ws.coord, [2, 1, 1], AxisymAxes::ZR_XY);
    let (s_rot, w_rot) = strain_and_vorticity(&grad_rot);
    assert!(s_rot < 1e-13, "solid-body rotation must have S == 0, got {s_rot}");
    assert!(
        (w_rot - 2.0 * omega_0).abs() < 1e-12,
        "solid-body rotation must have Omega == 2*Omega_0, got {w_rot}"
    );
}

#[test]
fn cylindrical_pope_vortex_stretching_activates_in_rz_round_jet() {
    let _guard = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(1.8e-5);
    let flux = field_efvm_riemann::Hllc;
    let bcs = SstBoundaryRegistry::default();
    let axes = AxisymAxes::ZR_XY;

    // 2-D r-z mesh (nz == 1): axial z in [0, 1], radial r in [0, 0.6].
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 6,
        ny: 8,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.6, 0.8, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let n_tot = mesh.n_cells_total();
    let rho0 = 1.2;
    let p0 = 101_325.0;
    let t0 = p0 / (rho0 * gas.r_gas);

    let mut cfd = CfdState::default();
    cfd.resize(n_tot);
    for c in 0..n_tot {
        let [z, r, _] = mesh.cell_centroid(c);
        // Spreading round jet in r-z: u_z = 60 * exp(-r^2 / R^2), u_r = 6 * r.
        let uz = 60.0 * (-(r * r) / (0.25 * 0.25)).exp() * (1.0 - 0.05 * z);
        let ur = 6.0 * r;
        cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho0, uz, ur, 0.0, p0, t0));
    }

    let mut ws = SstWorkspace::default();
    ws.populate_coords(&mesh, Some(axes));
    // Verify analytical Pope chi at an interior shear-layer cell (iz=3, ir=2).
    let raw = [4, 3, 1];
    let g_axisym = cell_grad_u_axisym(&mesh, &cfd.u, &ws.coord, raw, axes);
    let beta_star = 0.09;
    let omega_val = 200.0;
    let chi_axisym = pope_vortex_stretching_invariant(&g_axisym, beta_star, omega_val);
    let w_zr = 0.5 * (g_axisym[0][1] - g_axisym[1][0]);
    let ur_over_r = g_axisym[2][2];
    let chi_exact = (w_zr * w_zr * ur_over_r) / (beta_star * omega_val).powi(3);
    assert!(chi_axisym > 1e-3, "expected positive chi in r-z spreading jet, got {chi_axisym}");
    assert!(
        (chi_axisym - chi_exact).abs() / chi_exact < 1e-12,
        "chi mismatch: got {chi_axisym} vs exact {chi_exact}"
    );

    // Without hoop strain (grad[2][2] == 0), chi must be identically zero.
    let mut g_planar = g_axisym;
    g_planar[2][2] = 0.0;
    let chi_planar = pope_vortex_stretching_invariant(&g_planar, beta_star, omega_val);
    assert!(chi_planar.abs() < 1e-15, "planar 2D chi must be 0, got {chi_planar}");

    // Verify assemble_sst_rhs_with_workspace reduces d_rate_w when pope_round_jet == true.
    let run_rz = |pope: bool| -> (Vec<f64>, Vec<f64>) {
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let wdist = WallDistance { d: vec![f64::INFINITY; n_tot] };
        for c in 0..n_tot {
            sst.q[c] = SstVar::new(rho0 * 2.0, rho0 * omega_val);
            eddy.mu_t[c] = rho0 * 2.0 / omega_val;
            eddy.k[c] = 2.0;
        }
        let cfg = SstConfig { pope_round_jet: pope, axisym: Some(axes), ..SstConfig::default() };
        let mut ws_local = SstWorkspace::default();
        assemble_sst_rhs_with_workspace(
            &mesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
            Some(axes),
            &mut ws_local,
        );
        (sst.d_rate_k, sst.d_rate_w)
    };
    let (dk_off, dw_off) = run_rz(false);
    let (dk_on, dw_on) = run_rz(true);
    let mut reduced = 0usize;
    for j in 0..8 {
        for i in 0..6 {
            let c = mesh.idx(i, j, 0);
            assert_eq!(dk_on[c].to_bits(), dk_off[c].to_bits());
            assert!(dw_on[c] <= dw_off[c] + 1e-14);
            if dw_on[c] < dw_off[c] * 0.99 {
                reduced += 1;
            }
        }
    }
    assert!(reduced > 0, "Pope correction must reduce d_rate_w in r-z jet shear cells");
}

#[test]
fn axisym_sst_workspace_allocation_free_and_runs_on_axisymmetric_mesh() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_axisym::{
        AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh,
        AxisymmetricMeshPlugin, AxisymmetricSolverPlugin,
    };
    use field_efvm_boundary::{
        BoundaryPlugin, BoundaryRegistry, PressureOutlet, SlipWall, SubsonicInflow,
    };
    use field_efvm_solver::{AxisymViscousPlugin, SolverConfig};

    let gas = IdealGas::air();
    let rho = 1.2;
    let p = 101_325.0;
    let t = p / (rho * gas.r_gas);
    let u_jet = 100.0;
    let u_amb = 5.0;

    let mesh_cfg = UniformMeshConfig {
        nx: 12,
        ny: 8,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.6, 0.4, 0.1],
        x_edges: None,
        y_edges: Some(vec![0.0, 0.025, 0.05, 0.08, 0.12, 0.17, 0.23, 0.31, 0.40]),
        z_edges: None,
    };

    // First verify SstWorkspace reuse is strictly allocation-free on AxisymmetricMesh.
    {
        let amesh = AxisymmetricMesh::new(&mesh_cfg, 0.0);
        let n_tot = amesh.n_cells_total();
        let mut cfd = CfdState::default();
        cfd.resize(n_tot);
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let wdist = WallDistance { d: vec![f64::INFINITY; n_tot] };
        for c in 0..n_tot {
            let [_, r, _] = amesh.cell_centroid(c);
            let uz = u_amb + (u_jet - u_amb) * (-(r / 0.1).powi(2)).exp();
            cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho, uz, 0.0, 0.0, p, t));
            sst.q[c] = SstVar::new(rho * 1.0, rho * 200.0);
            eddy.mu_t[c] = rho * 1.0 / 200.0;
            eddy.k[c] = 1.0;
        }
        let cfg = SstConfig { pope_round_jet: true, ..SstConfig::default() };
        let bcs = SstBoundaryRegistry::default();
        let visc = Viscosity::Sutherland;
        let flux = field_efvm_riemann::Hllc;
        let mut ws = SstWorkspace::default();
        assemble_sst_rhs_with_workspace(
            &amesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
            Some(AxisymAxes::ZR_XY),
            &mut ws,
        );
        let ptrs_before = (ws.k.as_ptr(), ws.omega.as_ptr(), ws.mu_t.as_ptr(), ws.face_r.as_ptr());
        let caps_before = (ws.k.capacity(), ws.face_r.capacity());
        sst.rhs.fill(SstVar::ZERO);
        assemble_sst_rhs_with_workspace(
            &amesh,
            &cfd,
            &mut sst,
            &eddy,
            None,
            &gas,
            &gas,
            &visc,
            &flux,
            &cfg,
            &bcs,
            &wdist,
            Some(AxisymAxes::ZR_XY),
            &mut ws,
        );
        assert_eq!(
            (ws.k.as_ptr(), ws.omega.as_ptr(), ws.mu_t.as_ptr(), ws.face_r.as_ptr()),
            ptrs_before,
            "SstWorkspace reallocated on second call"
        );
        assert_eq!((ws.k.capacity(), ws.face_r.capacity()), caps_before);
    }

    // Next run a full coupled AxisymmetricMesh + AxisymViscousPlugin + SstPlugin (Pope ON) App.
    let bcs = BoundaryRegistry::default()
        .with(
            field_core::BoundarySide::XLo,
            SubsonicInflow { rho, u: u_amb, v: 0.0, w: 0.0, t },
        )
        .with(field_core::BoundarySide::XHi, PressureOutlet { p })
        .with(field_core::BoundarySide::YLo, AxisSymmetry)
        .with(field_core::BoundarySide::YHi, PressureOutlet { p })
        .with_axis(2, SlipWall);

    let sst_bcs = SstBoundaryRegistry::default()
        .with(field_core::BoundarySide::XLo, SstBc::Freestream { k: 0.5, omega: 100.0 })
        .with(field_core::BoundarySide::XHi, SstBc::Outflow)
        .with(field_core::BoundarySide::YLo, SstBc::Symmetry)
        .with(field_core::BoundarySide::YHi, SstBc::Freestream { k: 0.01, omega: 50.0 })
        .with_axis(2, SstBc::Symmetry);

    let mut app = App::new();
    app.add_plugins(field_core::CommPlugin)
        .add_plugins(field_core::FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(mesh_cfg))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |pos| {
            let r = pos[1].abs();
            let uz = u_amb + (u_jet - u_amb) * (-(r / 0.1).powi(2)).exp();
            gas.prim_to_cons(&PrimVar::new(rho, uz, 0.0, 0.0, p, t))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(bcs))
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY))
        .add_plugins(
            SstPlugin::<AxisymmetricMesh>::new(
                SstConfig { pope_round_jet: true, ..SstConfig::default() },
                0.5,
                100.0,
                sst_bcs,
            )
            .with_wall_distance(WallDistanceSpec::None),
        );
    app.add_resource(Viscosity::Sutherland);
    app.prepare();

    for _ in 0..(10 * 3) {
        app.run();
    }

    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
    let mut max_mut = 0.0f64;
    for j in 0..8 {
        for i in 0..12 {
            let c = mesh.idx(i, j, 0);
            let pr = gas.cons_to_prim(&cfd.u[c]);
            assert!(pr.rho.is_finite() && pr.rho > 0.0, "bad rho at ({i},{j})");
            assert!(pr.p.is_finite() && pr.p > 0.0, "bad p at ({i},{j})");
            assert!(sst.q[c].rho_k.is_finite() && sst.q[c].rho_k > 0.0, "bad k at ({i},{j})");
            assert!(
                sst.q[c].rho_omega.is_finite() && sst.q[c].rho_omega > 0.0,
                "bad omega at ({i},{j})"
            );
            assert!(eddy.mu_t[c].is_finite() && eddy.mu_t[c] >= 0.0, "bad mu_t at ({i},{j})");
            max_mut = max_mut.max(eddy.mu_t[c]);
        }
    }
    assert!(max_mut > 0.0, "expected positive eddy viscosity in axisymmetric jet");
}

#[test]
fn plain_periodic_ghosts_get_the_omega_of_the_wall_function() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;

    use field_core::MeshScheduleSet;
    use grass_scheduler::Res;

    let gas = IdealGas::air();
    let (rho, t) = (1.2, 293.0);
    let p = rho * gas.r_gas * t;
    let mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.1, 0.02, 0.01],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let sides = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, IsothermalWall::stationary(t))
        .with_axis(2, SlipWall);
    let sst_sides = SstBoundaryRegistry::default()
        .with_axis(0, SstBc::Periodic)
        .with_axis(1, SstBc::Wall);
    let cfg = SstConfig {
        wall_treatment: WallTreatment::standard_wall_function(),
        ..Default::default()
    };
    let checked = Arc::new(AtomicUsize::new(0));
    let count = Arc::clone(&checked);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |x| {
            let u = 60.0 * (1.0 + 0.1 * (2.0 * PI * x[0] / 0.1).sin());
            gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, t))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(SstPlugin::<UniformMesh>::new(cfg, 2.0, 4000.0, sst_sides));
    app.add_update_system(
        move |mesh: Res<UniformMesh>, reg: Res<FieldRegistry>| {
            let q = &reg.expect::<SstState>("sst").q;
            for j in 2..10 {
                for (ghost, owned) in [(0, 8), (1, 9), (10, 2), (11, 3)] {
                    let [a, b] = [ghost, owned].map(|i| q[mesh.idx_raw(i, j, 2)].rho_omega);
                    assert_eq!(a, b, "row {j}, ghost {ghost}");
                }
            }
            count.fetch_add(1, Ordering::Relaxed);
        },
        MeshScheduleSet::PreFlux,
    );
    app.add_resource(Viscosity::default());
    app.add_resource(Prandtl::default());
    app.prepare();
    for _ in 0..6 {
        app.run();
    }
    assert_eq!(checked.load(Ordering::Relaxed), 6);
}
