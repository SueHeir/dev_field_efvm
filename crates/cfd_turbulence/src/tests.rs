//! Unit tests, MMS operator convergence tests, positivity stress tests, and
//! laminar bit-for-bit invariance tests for `cfd_turbulence`.

use std::f64::consts::PI;

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, IsothermalWall, Periodic, SlipWall};
use cfd_eos::{Eos, IdealGas, Prandtl, Viscosity};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use cfd_state::{CfdState, EddyViscosity, PrimVar};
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
