//! Validation benchmark for [`EquilibriumAir`] (Srinivasan, Tannehill &
//! Weilmuenster 1987, **NASA RP-1181** Tables A1–A6) across three physics
//! gates (plus workspace zero-regression Gate 4 run in CI / `sweep.py`):
//!
//! - **G1**: Thermodynamic consistency — exact NASA RP-1181 Tables 10–12
//!   juncture verification, `cons <-> prim` and `(p, T) <-> (rho, e)`
//!   invertibility, strict `c^2 > 0` and positivity-failure signalling,
//!   `IdealGas` bit-for-bit invariance, and continuity across `Y` and `Z`
//!   curve-fit patch boundaries.
//! - **G2**: 1-D piston-driven normal-shock Rankine-Hugoniot jumps across
//!   `M_1 = 4, 6, 8, 10, 12, 15` (`p_1 = 1 kPa`, `T_1 = 300 K`) vs
//!   [`normal_shock_equilibrium_air`], quantifying post-shock `T_2` drop and
//!   `rho_2/rho_1` rise vs [`IdealGas`] (NACA 1135) and
//!   [`ThermallyPerfectGas`].
//! - **G3**: High-temperature dissociating-air 1-D shock tube
//!   (`T_L = 6000 K, p_L = 10 bar` into `T_R = 300 K, p_R = 1 bar`) with
//!   [`PositivityTripwirePlugin`] across `Hllc`, `Rusanov`, and `AusmPlusUp`,
//!   grid refinement (`N = 100, 200, 400` vs `N = 1200`), real-gas sensitivity
//!   vs `IdealGas` / `ThermallyPerfectGas`, and viscous isothermal-wall heat
//!   flux via `field_efvm_diag::wall_flux::WallFluxCache`.
//!
//! Usage:
//!   bench_equilibrium_air              # run all gates sequentially
//!   bench_equilibrium_air --case g1    # run Gate 1 only
//!   bench_equilibrium_air --case g2    # run Gate 2 (Mach 4..15) only
//!   bench_equilibrium_air --case g3    # run Gate 3 (shock tube + wall flux) only

use std::env;
use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, SlipWall, SupersonicInflow,
    SupersonicOutflow,
};
use field_efvm_diag::wall_flux::WallFluxCache;
use field_efvm_eos::gasdynamics::{normal_shock_rho_ratio, normal_shock_t_ratio};
use field_efvm_eos::{
    normal_shock_equilibrium_air, normal_shock_thermally_perfect, Eos, EquilibriumAir, IdealGas,
    Prandtl, ThermallyPerfectGas, Viscosity, E0_RP1181, P0_RP1181, RHO0_RP1181, R_AIR_RP1181,
};
use field_efvm_solver::{
    CfdStatePlugin, EquilibriumAirPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    PositivityTripwire, PositivityTripwirePlugin, SlopeLimiter, SolverConfig, SolverPlugin,
    SolverState, ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, WallFaceTemperatures};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;

#[derive(Clone, Copy)]
enum FluxChoice {
    Hllc,
    Rusanov,
    Ausm,
}

impl FluxChoice {
    fn label(self) -> &'static str {
        match self {
            FluxChoice::Hllc => "hllc",
            FluxChoice::Rusanov => "rusanov",
            FluxChoice::Ausm => "ausm_plus_up",
        }
    }
}

#[derive(Clone, Copy)]
enum EosChoice {
    Equilibrium,
    ThermallyPerfect,
    Ideal,
}

impl EosChoice {
    fn label(self) -> &'static str {
        match self {
            EosChoice::Equilibrium => "equilibrium_air",
            EosChoice::ThermallyPerfect => "thermally_perfect",
            EosChoice::Ideal => "ideal_gas",
        }
    }
}

struct GateResult {
    id: String,
    passed: bool,
    detail: String,
}

fn out_dir() -> PathBuf {
    let dir = PathBuf::from("examples/bench_equilibrium_air/out");
    fs::create_dir_all(&dir).expect("create bench out dir");
    dir
}

// ─── Gate 1: Thermodynamic consistency ───────────────────────────────────────

fn run_gate1(gates: &mut Vec<GateResult>) {
    let eq = EquilibriumAir::air();
    let cp = IdealGas::air();

    // G1a: NASA RP-1181 Tables 10, 11, 12 juncture-point verification.
    let mut max_p_err = 0.0_f64;
    let mut max_a_err = 0.0_f64;
    let mut max_t_err = 0.0_f64;

    let table10: &[(f64, f64, f64, f64)] = &[
        (-7.0, 0.65, 1.79e-2, 1.81e-2),
        (-7.0, 1.50, 7.32e-2, 7.38e-2),
        (-7.0, 2.20, 1.90e-1, 1.90e-1),
        (-7.0, 3.05, 8.72e-1, 8.72e-1),
        (-7.0, 3.40, 2.62e0, 2.63e0),
        (-5.0, 1.50, 8.17e0, 8.19e0),
        (-5.0, 2.20, 2.16e1, 2.18e1),
        (-5.0, 3.05, 1.05e2, 1.06e2),
        (-5.0, 3.40, 3.15e2, 3.16e2),
        (-3.0, 0.65, 1.80e2, 1.81e2),
        (-3.0, 1.50, 9.12e2, 9.13e2),
        (-3.0, 2.22, 2.61e3, 2.63e3),
        (-3.0, 2.95, 1.09e4, 1.09e4),
        (-1.0, 1.50, 9.80e4, 9.81e4),
        (-1.0, 2.22, 3.08e5, 3.08e5),
        (-1.0, 2.95, 1.39e6, 1.39e6),
        (0.0, 0.65, 1.80e5, 1.81e5),
        (0.0, 1.70, 1.36e6, 1.36e6),
        (0.0, 2.35, 4.11e6, 4.11e6),
        (2.0, 1.70, 1.45e8, 1.43e8),
        (2.0, 2.35, 4.91e8, 5.00e8),
    ];
    for &(y, z, lo_ref, hi_ref) in table10 {
        let rho = RHO0_RP1181 * 10.0_f64.powf(y);
        let p_lo = eq.pressure_from_rho_e(rho, E0_RP1181 * 10.0_f64.powf(z - 1e-6));
        let p_hi = eq.pressure_from_rho_e(rho, E0_RP1181 * 10.0_f64.powf(z + 1e-6));
        max_p_err = max_p_err
            .max((p_lo - lo_ref).abs() / lo_ref)
            .max((p_hi - hi_ref).abs() / hi_ref);
    }

    let table11: &[(f64, f64, f64, f64)] = &[
        (-7.0, 0.65, 440.0, 441.0),
        (-7.0, 1.50, 769.0, 790.0),
        (-7.0, 2.20, 1250.0, 1260.0),
        (-7.0, 3.05, 2718.0, 2733.0),
        (-7.0, 3.40, 4731.0, 4715.0),
        (-3.0, 1.50, 902.0, 904.0),
        (-3.0, 2.22, 1498.0, 1506.0),
        (-3.0, 2.95, 3115.0, 3116.0),
        (0.0, 0.65, 442.0, 441.0),
        (0.0, 1.70, 1120.0, 1118.0),
        (0.0, 2.35, 1924.0, 1924.0),
        (2.0, 1.70, 1171.0, 1164.0),
        (2.0, 2.35, 2141.0, 2166.0),
    ];
    for &(y, z, lo_ref, hi_ref) in table11 {
        let rho = RHO0_RP1181 * 10.0_f64.powf(y);
        let a_lo = eq.sound_speed_from_rho_e(rho, E0_RP1181 * 10.0_f64.powf(z - 1e-6));
        let a_hi = eq.sound_speed_from_rho_e(rho, E0_RP1181 * 10.0_f64.powf(z + 1e-6));
        max_a_err = max_a_err
            .max((a_lo - lo_ref).abs() / lo_ref)
            .max((a_hi - hi_ref).abs() / hi_ref);
    }

    let table12: &[(f64, f64, f64, f64)] = &[
        (-7.0, 0.25, 486.0, 481.0),
        (-7.0, 0.95, 2112.0, 2091.0),
        (-7.0, 1.40, 4033.0, 4034.0),
        (-7.0, 1.95, 7868.0, 7869.0),
        (-3.0, 0.25, 486.0, 481.0),
        (-3.0, 0.95, 2347.0, 2366.0),
        (-3.0, 1.40, 5090.0, 5088.0),
        (-3.0, 2.00, 11190.0, 11177.0),
        (0.0, 0.25, 486.0, 482.0),
        (0.0, 0.95, 2408.0, 2414.0),
        (0.0, 1.45, 6242.0, 6265.0),
        (2.0, 0.95, 2416.0, 2416.0),
        (2.0, 1.45, 6955.0, 6960.0),
    ];
    for &(y, z_t, lo_ref, hi_ref) in table12 {
        let rho = RHO0_RP1181 * 10.0_f64.powf(y);
        let p_lo = P0_RP1181 * 10.0_f64.powf(y + z_t - 1e-6);
        let p_hi = P0_RP1181 * 10.0_f64.powf(y + z_t + 1e-6);
        let t_lo = eq.temperature_from_p_rho(p_lo, rho);
        let t_hi = eq.temperature_from_p_rho(p_hi, rho);
        max_t_err = max_t_err
            .max((t_lo - lo_ref).abs() / lo_ref)
            .max((t_hi - hi_ref).abs() / hi_ref);
    }

    let g1a_pass = max_p_err < 0.015 && max_a_err < 0.015 && max_t_err < 0.015;
    gates.push(GateResult {
        id: "G1a_rp1181_juncture_tables".into(),
        passed: g1a_pass,
        detail: format!(
            "max rel err vs RP-1181 Tables 10/11/12: p={:.3}%, a={:.3}%, T={:.3}% (band <1.5%)",
            100.0 * max_p_err,
            100.0 * max_a_err,
            100.0 * max_t_err
        ),
    });

    // G1b: Invertibility, positive c^2, positivity signalling, IdealGas bitwise invariance.
    let mut max_rt_p = 0.0_f64;
    let mut max_rt_t = 0.0_f64;
    let mut max_pt_rho = 0.0_f64;
    let mut min_c2 = f64::INFINITY;
    let mut n_tested = 0usize;

    let mut thermo_csv = File::create(out_dir().join("g1_thermo_surface.csv")).unwrap();
    writeln!(thermo_csv, "Y,Z,rho,e,p,T,a,gamma_tilde,gamma_s,Z_comp,cp").unwrap();

    for iy in 0..=18 {
        let y = -6.5 + 0.5 * iy as f64; // -6.5 .. +2.5
        let rho = RHO0_RP1181 * 10.0_f64.powf(y);
        let z_hi = if y > -0.6 { 2.6 } else if y > -4.6 { 2.9 } else { 3.3 };
        let n_z = 24;
        for iz in 0..=n_z {
            let z = 0.2 + (z_hi - 0.2) * (iz as f64 / n_z as f64);
            let e = E0_RP1181 * 10.0_f64.powf(z);
            let p = eq.pressure_from_rho_e(rho, e);
            let t = eq.temperature_from_rho_e(rho, e);
            let a = eq.sound_speed_from_rho_e(rho, e);
            let gt = eq.gamma_tilde(rho, e);
            let gs = eq.gamma_isentropic(rho, e);
            let zc = eq.compressibility(rho, e);
            let cp_val = eq.cp_from_rho_e(rho, e);

            if iy % 3 == 0 {
                writeln!(
                    thermo_csv,
                    "{y:.3},{z:.4},{rho:.6e},{e:.6e},{p:.6e},{t:.3},{a:.3},{gt:.6},{gs:.6},{zc:.6},{cp_val:.3}"
                )
                .unwrap();
            }

            min_c2 = min_c2.min(a * a);
            let prim = PrimVar::new(rho, 850.0, -120.0, 30.0, p, t);
            let cons = eq.prim_to_cons(&prim);
            let prim2 = eq.cons_to_prim(&cons);
            max_rt_p = max_rt_p.max((prim2.p - p).abs() / p);
            max_rt_t = max_rt_t.max((prim2.t - t).abs() / t);

            let rho_inv = eq.density_from_p_t_eq(p, t);
            max_pt_rho = max_pt_rho.max((rho_inv - rho).abs() / rho);
            n_tested += 1;
        }
    }

    // Positivity failure signalling (must NOT clamp)
    let bad_e = ConsVar::new(1.0, 0.0, 0.0, 0.0, -100.0);
    let bad_rho = ConsVar::new(-0.1, 0.0, 0.0, 0.0, 1.0e5);
    let pos_ok = eq.pressure(&bad_e) < 0.0
        && eq.sound_speed(&bad_e).is_nan()
        && eq.pressure(&bad_rho).is_nan()
        && eq.sound_speed(&bad_rho).is_nan();

    // IdealGas bit-for-bit invariance
    let u_id = cp.prim_to_cons(&PrimVar::new(1.225, 100.0, 0.0, 0.0, 101_325.0, 288.15));
    let ideal_bitwise = cp.cp_state(&u_id).to_bits() == cp.cp_const().to_bits()
        && cp.gamma_state(&u_id).to_bits() == cp.gamma.to_bits()
        && cp.temperature_from_p_rho(101_325.0, 1.225).to_bits()
            == (101_325.0 / (1.225 * cp.r_gas)).to_bits()
        && cp.isothermal_wall_ghost_density(1.225, 101_325.0, 500.0, 300.0).to_bits()
            == (1.225_f64 * (500.0_f64 / 300.0_f64)).to_bits();

    let g1b_pass = max_rt_p < 1e-10
        && max_rt_t < 1e-9
        && max_pt_rho < 1e-9
        && min_c2 > 0.0
        && min_c2.is_finite()
        && pos_ok
        && ideal_bitwise;
    gates.push(GateResult {
        id: "G1b_invertibility_and_positivity".into(),
        passed: g1b_pass,
        detail: format!(
            "{n_tested} states: max_rt_p={max_rt_p:.2e}, max_rt_T={max_rt_t:.2e}, max_(p,T)->rho={max_pt_rho:.2e}, min_c2={min_c2:.2e}, pos_signal={pos_ok}, ideal_bitwise={ideal_bitwise}"
        ),
    });

    // G1c: Continuity across Y density-region boundaries and Z patch boundaries.
    let mut max_y_jump = 0.0_f64;
    for &y_b in &[-4.5_f64, -0.5_f64] {
        for iz in 0..=20 {
            let z = 0.3 + 0.115 * iz as f64;
            let e = E0_RP1181 * 10.0_f64.powf(z);
            let rho_l = RHO0_RP1181 * 10.0_f64.powf(y_b - 1e-6);
            let rho_r = RHO0_RP1181 * 10.0_f64.powf(y_b + 1e-6);
            let jp = (eq.pressure_from_rho_e(rho_l, e) - eq.pressure_from_rho_e(rho_r, e)).abs()
                / eq.pressure_from_rho_e(rho_l, e);
            let ja = (eq.sound_speed_from_rho_e(rho_l, e) - eq.sound_speed_from_rho_e(rho_r, e))
                .abs()
                / eq.sound_speed_from_rho_e(rho_l, e);
            let jt = (eq.temperature_from_rho_e(rho_l, e) - eq.temperature_from_rho_e(rho_r, e))
                .abs()
                / eq.temperature_from_rho_e(rho_l, e);
            max_y_jump = max_y_jump.max(jp).max(ja).max(jt);
        }
    }

    let mut max_z_jump_p = 0.0_f64;
    let mut max_z_jump_a = 0.0_f64;
    let mut max_z_jump_t = 0.0_f64;
    let z_breaks: &[(&[f64], &[f64])] = &[
        (&[-7.0, -6.0, -5.0], &[0.65, 1.50, 2.20, 3.05, 3.40]),
        (&[-4.0, -3.0, -2.0, -1.0], &[0.65, 1.50, 2.22, 2.95]),
        (&[0.0, 1.0, 2.0], &[0.65, 1.70, 2.35]),
    ];
    for &(ys, zs) in z_breaks {
        for &y in ys {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            for &z in zs {
                let e_l = E0_RP1181 * 10.0_f64.powf(z - 1e-6);
                let e_r = E0_RP1181 * 10.0_f64.powf(z + 1e-6);
                let pl = eq.pressure_from_rho_e(rho, e_l);
                let pr = eq.pressure_from_rho_e(rho, e_r);
                let al = eq.sound_speed_from_rho_e(rho, e_l);
                let ar = eq.sound_speed_from_rho_e(rho, e_r);
                let tl = eq.temperature_from_rho_e(rho, e_l);
                let tr = eq.temperature_from_rho_e(rho, e_r);
                max_z_jump_p = max_z_jump_p.max((pl - pr).abs() / pl);
                max_z_jump_a = max_z_jump_a.max((al - ar).abs() / al);
                max_z_jump_t = max_z_jump_t.max((tl - tr).abs() / tl);
            }
        }
    }

    let g1c_pass =
        max_y_jump < 1e-3 && max_z_jump_p < 0.025 && max_z_jump_a < 0.035 && max_z_jump_t < 0.025;
    gates.push(GateResult {
        id: "G1c_patch_boundary_continuity".into(),
        passed: g1c_pass,
        detail: format!(
            "Y-blend max jump={:.4}% (band <0.1%); Z-seam max jumps: p={:.2}%, a={:.2}%, T={:.2}% (RP-1181 band <2.5%/3.5%/2.5%)",
            100.0 * max_y_jump,
            100.0 * max_z_jump_p,
            100.0 * max_z_jump_a,
            100.0 * max_z_jump_t
        ),
    });
}

// ─── Gate 2: Normal-shock Rankine-Hugoniot across Mach 4–15 ──────────────────

struct ShockCaptureResult {
    rho_ratio: f64,
    p_ratio: f64,
    t_ratio: f64,
    t2: f64,
    tripped: bool,
}

fn run_piston_normal_shock(m1: f64, p1: f64, t1: f64, n: usize) -> ShockCaptureResult {
    let eq = EquilibriumAir::air();
    let rho1 = eq.density_from_p_t_eq(p1, t1);
    let e1 = eq.internal_energy_from_p_rho(p1, rho1);
    let a1 = eq.sound_speed_from_rho_e(rho1, e1);
    let u1_shock_frame = m1 * a1;
    let exact = normal_shock_equilibrium_air(&eq, p1, t1, u1_shock_frame);

    // Wall (piston) frame: u2 = 0 at XHi SlipWall; gas flows in at u_in = u1 - u2.
    let u_in = u1_shock_frame - exact.u2;
    let u_init = eq.prim_to_cons(&PrimVar::new(rho1, u_in, 0.0, 0.0, p1, t1));

    // Shock propagates leftward at speed w_s = exact.u2. Run until shock reaches x ≈ 0.65.
    let t_end = 0.35 / exact.u2;

    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(
        BoundarySide::XLo,
        SupersonicInflow {
            rho: rho1,
            u: u_in,
            v: 0.0,
            w: 0.0,
            p: p1,
        },
    );
    bcs.set(BoundarySide::XHi, SlipWall);

    let dx = 1.0 / n as f64;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, dx, dx],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| u_init))
    .add_plugins(EquilibriumAirPlugin::air())
    .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        viscous: false,
        fixed_dt: None,
    }))
    .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();
    while app.get_resource_ref::<SolverState>().unwrap().time < t_end
        && field_efvm_solver::unusable_state(&app).is_none()
    {
        for _ in 0..3 {
            app.run();
        }
    }

    let tripped = field_efvm_solver::unusable_state(&app).is_some()
        || app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    // Sample post-shock plateau in x ∈ [0.80, 0.94] (well behind shock at ~0.65,
    // away from wall-heating entropy layer at x = 1.0).
    let mut sum_rho = 0.0;
    let mut sum_p = 0.0;
    let mut sum_t = 0.0;
    let mut count = 0usize;
    for i in 0..n {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        if (0.80..=0.94).contains(&x) {
            let prim = eq.cons_to_prim(&state.u[c]);
            sum_rho += prim.rho;
            sum_p += prim.p;
            sum_t += prim.t;
            count += 1;
        }
    }
    let rho2 = sum_rho / count as f64;
    let p2 = sum_p / count as f64;
    let t2 = sum_t / count as f64;
    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    ShockCaptureResult {
        rho_ratio: measured(rho2 / rho1),
        p_ratio: measured(p2 / p1),
        t_ratio: measured(t2 / t1),
        t2: measured(t2),
        tripped,
    }
}

/// The larger value, or NaN if either is NaN: `f64::max` would hide a lost run.
fn max_or_nan(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

fn run_gate2(gates: &mut Vec<GateResult>) {
    let eq = EquilibriumAir::air();
    let tp = ThermallyPerfectGas::air();
    let cp = IdealGas::air();
    let p1 = 1000.0; // 1 kPa (~31 km altitude)
    let t1 = 300.0;
    let rho1 = eq.density_from_p_t_eq(p1, t1);
    let e1 = eq.internal_energy_from_p_rho(p1, rho1);
    let a1 = eq.sound_speed_from_rho_e(rho1, e1);

    let machs = [4.0, 6.0, 8.0, 10.0, 12.0, 15.0];
    let mut csv = File::create(out_dir().join("g2_normal_shock_mach_sweep.csv")).unwrap();
    writeln!(
        csv,
        "M1,rho_ratio_eq_exact,p_ratio_eq_exact,T2_eq_exact,Z2_eq,rho_ratio_eq_cfd,p_ratio_eq_cfd,T2_eq_cfd,err_rho_pct,err_p_pct,err_T_pct,rho_ratio_tp,T2_tp,rho_ratio_cp,T2_cp,tripped"
    )
    .unwrap();

    let mut max_err_rho = 0.0_f64;
    let mut max_err_p = 0.0_f64;
    let mut max_err_t = 0.0_f64;
    let mut any_tripped = false;
    let mut trend_ok = true;
    let mut m15_summary = String::new();

    for &m1 in &machs {
        let u1 = m1 * a1;
        let ex_eq = normal_shock_equilibrium_air(&eq, p1, t1, u1);
        let ex_tp = normal_shock_thermally_perfect(&tp, p1, t1, u1);
        let cp_rho = normal_shock_rho_ratio(m1, cp.gamma);
        let cp_t2 = t1 * normal_shock_t_ratio(m1, cp.gamma);

        let cfd = run_piston_normal_shock(m1, p1, t1, 200);
        let err_rho = (cfd.rho_ratio - ex_eq.rho_ratio).abs() / ex_eq.rho_ratio;
        let err_p = (cfd.p_ratio - ex_eq.p_ratio).abs() / ex_eq.p_ratio;
        let err_t = (cfd.t_ratio - ex_eq.t_ratio).abs() / ex_eq.t_ratio;

        max_err_rho = max_or_nan(max_err_rho, err_rho);
        max_err_p = max_or_nan(max_err_p, err_p);
        max_err_t = max_or_nan(max_err_t, err_t);
        any_tripped |= cfd.tripped;

        if m1 >= 10.0 {
            let t_drop_cp = ex_eq.t2 < 0.70 * cp_t2;
            let t_drop_tp = ex_eq.t2 < 0.85 * ex_tp.t2;
            let rho_rise_cp = ex_eq.rho_ratio > 1.50 * cp_rho;
            let rho_rise_tp = ex_eq.rho_ratio > 1.25 * ex_tp.rho_ratio;
            let dissoc = ex_eq.z2 > 1.10;
            trend_ok &= t_drop_cp && t_drop_tp && rho_rise_cp && rho_rise_tp && dissoc;
        }
        if m1 >= 12.0 {
            trend_ok &= ex_eq.z2 > 1.15;
        }
        if m1 >= 15.0 {
            trend_ok &= ex_eq.t2 < 0.50 * cp_t2
                && ex_eq.rho_ratio > 1.80 * cp_rho
                && ex_eq.z2 > 1.25;
        }
        if (m1 - 15.0).abs() < 1e-6 {
            m15_summary = format!(
                "M=15: T2_eq={:.0} K vs TP={:.0} K ({:+.1}%) vs CP={:.0} K ({:+.1}%); rho2/rho1_eq={:.2} vs TP={:.2} ({:+.1}%) vs CP={:.2} ({:+.1}%); Z2={:.3}",
                ex_eq.t2,
                ex_tp.t2,
                100.0 * (ex_eq.t2 - ex_tp.t2) / ex_tp.t2,
                cp_t2,
                100.0 * (ex_eq.t2 - cp_t2) / cp_t2,
                ex_eq.rho_ratio,
                ex_tp.rho_ratio,
                100.0 * (ex_eq.rho_ratio - ex_tp.rho_ratio) / ex_tp.rho_ratio,
                cp_rho,
                100.0 * (ex_eq.rho_ratio - cp_rho) / cp_rho,
                ex_eq.z2
            );
        }

        writeln!(
            csv,
            "{m1:.1},{:.6},{:.6},{:.3},{:.5},{:.6},{:.6},{:.3},{:.4},{:.4},{:.4},{:.6},{:.3},{:.6},{:.3},{}",
            ex_eq.rho_ratio,
            ex_eq.p_ratio,
            ex_eq.t2,
            ex_eq.z2,
            cfd.rho_ratio,
            cfd.p_ratio,
            cfd.t2,
            100.0 * err_rho,
            100.0 * err_p,
            100.0 * err_t,
            ex_tp.rho_ratio,
            ex_tp.t2,
            cp_rho,
            cp_t2,
            cfd.tripped
        )
        .unwrap();
    }

    let g2a_pass = !any_tripped && max_err_rho < 0.01 && max_err_p < 0.01 && max_err_t < 0.01;
    gates.push(GateResult {
        id: "G2a_normal_shock_mach_4_to_15".into(),
        passed: g2a_pass,
        detail: format!(
            "Mach 4..15 (N=200 HLLC): max err rho={:.3}%, p={:.3}%, T={:.3}% (band <1.0%), tripped={any_tripped}",
            100.0 * max_err_rho,
            100.0 * max_err_p,
            100.0 * max_err_t
        ),
    });
    gates.push(GateResult {
        id: "G2b_dissociation_trend_vs_cp_tp".into(),
        passed: trend_ok,
        detail: m15_summary,
    });
}

// ─── Gate 3: High-temperature 1-D shock tube & viscous wall heat flux ────────

struct ShockTubeRun {
    tripped: bool,
    min_rho: f64,
    min_p: f64,
    profile: Vec<(f64, f64, f64, f64, f64)>, // (x, rho, u, p, T)
}

fn run_high_temp_shock_tube(n: usize, eos_choice: EosChoice, flux: FluxChoice) -> ShockTubeRun {
    let t_end = 1.6e-4;
    let x0 = 0.5;
    let p_l = 1.0e6; // 10 bar
    let t_l = 6000.0; // 6000 K (O2 fully dissociated, N2 dissociating)
    let p_r = 1.0e5; // 1 bar
    let t_r = 300.0;

    let eq = EquilibriumAir::air();
    let tp = ThermallyPerfectGas::air();
    let cp = IdealGas::air();

    let (u_l, u_r) = match eos_choice {
        EosChoice::Equilibrium => {
            let rho_l = eq.density_from_p_t_eq(p_l, t_l);
            let rho_r = eq.density_from_p_t_eq(p_r, t_r);
            (
                eq.prim_to_cons(&PrimVar::new(rho_l, 0.0, 0.0, 0.0, p_l, t_l)),
                eq.prim_to_cons(&PrimVar::new(rho_r, 0.0, 0.0, 0.0, p_r, t_r)),
            )
        }
        EosChoice::ThermallyPerfect => {
            let r = tp.r_gas();
            let rho_l = p_l / (r * t_l);
            let rho_r = p_r / (r * t_r);
            (
                tp.prim_to_cons(&PrimVar::new(rho_l, 0.0, 0.0, 0.0, p_l, t_l)),
                tp.prim_to_cons(&PrimVar::new(rho_r, 0.0, 0.0, 0.0, p_r, t_r)),
            )
        }
        EosChoice::Ideal => {
            let r = cp.r_gas();
            let rho_l = p_l / (r * t_l);
            let rho_r = p_r / (r * t_r);
            (
                cp.prim_to_cons(&PrimVar::new(rho_l, 0.0, 0.0, 0.0, p_l, t_l)),
                cp.prim_to_cons(&PrimVar::new(rho_r, 0.0, 0.0, 0.0, p_r, t_r)),
            )
        }
    };

    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::XLo, SupersonicOutflow);
    bcs.set(BoundarySide::XHi, SupersonicOutflow);

    let dx = 1.0 / n as f64;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, dx, dx],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |pos| if pos[0] < x0 { u_l } else { u_r }));

    match eos_choice {
        EosChoice::Equilibrium => {
            app.add_plugins(EquilibriumAirPlugin::air());
        }
        EosChoice::ThermallyPerfect => {
            app.add_plugins(ThermallyPerfectGasPlugin::air());
        }
        EosChoice::Ideal => {
            app.add_plugins(IdealGasPlugin);
        }
    }

    match flux {
        FluxChoice::Hllc => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod));
        }
        FluxChoice::Rusanov => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::rusanov().with_limiter(SlopeLimiter::Minmod),
            );
        }
        FluxChoice::Ausm => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::ausm_plus_up(1.0).with_limiter(SlopeLimiter::Minmod),
            );
        }
    }

    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();
    while app.get_resource_ref::<SolverState>().unwrap().time < t_end
        && field_efvm_solver::unusable_state(&app).is_none()
    {
        for _ in 0..3 {
            app.run();
        }
    }

    let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
    let tripped = field_efvm_solver::unusable_state(&app).is_some() || tw.0.tripped();
    let min_rho = tw.0.min_rho();
    let min_p = tw.0.min_p();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    let mut profile = Vec::with_capacity(n);
    for i in 0..n {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        let prim = match eos_choice {
            EosChoice::Equilibrium => eq.cons_to_prim(&state.u[c]),
            EosChoice::ThermallyPerfect => tp.cons_to_prim(&state.u[c]),
            EosChoice::Ideal => cp.cons_to_prim(&state.u[c]),
        };
        let [rho, u, p, t] = [prim.rho, prim.u, prim.p, prim.t].map(measured);
        profile.push((x, rho, u, p, t));
    }

    ShockTubeRun {
        tripped,
        min_rho,
        min_p,
        profile,
    }
}

/// Relative L1 difference between a coarse profile and a reference profile
/// (linearly interpolated at coarse cell centroids).
fn l1_rel_diff(
    a: &[(f64, f64, f64, f64, f64)],
    ref_p: &[(f64, f64, f64, f64, f64)],
) -> (f64, f64, f64) {
    let interp = |x: f64| -> (f64, f64, f64) {
        let idx = ref_p.partition_point(|pt| pt.0 < x);
        if idx == 0 {
            let p = ref_p[0];
            (p.1, p.3, p.4)
        } else if idx >= ref_p.len() {
            let p = *ref_p.last().unwrap();
            (p.1, p.3, p.4)
        } else {
            let p0 = ref_p[idx - 1];
            let p1 = ref_p[idx];
            let t = (x - p0.0) / (p1.0 - p0.0);
            (
                p0.1 + t * (p1.1 - p0.1),
                p0.3 + t * (p1.3 - p0.3),
                p0.4 + t * (p1.4 - p0.4),
            )
        }
    };

    let (mut er, mut ep, mut et) = (0.0, 0.0, 0.0);
    let (mut nr, mut np, mut nt) = (0.0, 0.0, 0.0);
    for &(x, rho, _, p, t) in a {
        let (rr, rp, rt) = interp(x);
        er += (rho - rr).abs();
        ep += (p - rp).abs();
        et += (t - rt).abs();
        nr += rr.abs();
        np += rp.abs();
        nt += rt.abs();
    }
    (er / nr, ep / np, et / nt)
}

fn write_profile_csv(path: PathBuf, profile: &[(f64, f64, f64, f64, f64)]) {
    let mut f = File::create(path).unwrap();
    writeln!(f, "x,rho,u,p,T").unwrap();
    for &(x, rho, u, p, t) in profile {
        writeln!(f, "{x:.6},{rho:.6e},{u:.6e},{p:.6e},{t:.3}").unwrap();
    }
}

struct WallFluxResult {
    t_stag: f64,
    q_wall: f64,
    tripped: bool,
}

fn run_stagnation_wall_heatflux(eos_choice: EosChoice) -> WallFluxResult {
    let eq = EquilibriumAir::air();
    let tp = ThermallyPerfectGas::air();
    let cp = IdealGas::air();

    let p1 = 1000.0;
    let t1 = 300.0;
    let u_in = 2200.0; // ~M 6.3 inflow toward stationary isothermal end-wall -> M ~ 8 reflected shock
    let t_wall = 300.0;
    let n = 120;
    let t_end = 1.5e-4;

    let (rho1, u_init) = match eos_choice {
        EosChoice::Equilibrium => {
            let rho = eq.density_from_p_t_eq(p1, t1);
            (rho, eq.prim_to_cons(&PrimVar::new(rho, u_in, 0.0, 0.0, p1, t1)))
        }
        EosChoice::ThermallyPerfect => {
            let rho = p1 / (tp.r_gas() * t1);
            (rho, tp.prim_to_cons(&PrimVar::new(rho, u_in, 0.0, 0.0, p1, t1)))
        }
        EosChoice::Ideal => {
            let rho = p1 / (cp.r_gas() * t1);
            (rho, cp.prim_to_cons(&PrimVar::new(rho, u_in, 0.0, 0.0, p1, t1)))
        }
    };

    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(
        BoundarySide::XLo,
        SupersonicInflow {
            rho: rho1,
            u: u_in,
            v: 0.0,
            w: 0.0,
            p: p1,
        },
    );
    bcs.set(BoundarySide::XHi, IsothermalWall::stationary(t_wall));

    let dx = 1.0 / n as f64;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, dx, dx],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| u_init));

    match eos_choice {
        EosChoice::Equilibrium => {
            app.add_plugins(EquilibriumAirPlugin::air());
        }
        EosChoice::ThermallyPerfect => {
            app.add_plugins(ThermallyPerfectGasPlugin::air());
        }
        EosChoice::Ideal => {
            app.add_plugins(IdealGasPlugin);
        }
    }

    app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();
    while app.get_resource_ref::<SolverState>().unwrap().time < t_end
        && field_efvm_solver::unusable_state(&app).is_none()
    {
        for _ in 0..3 {
            app.run();
        }
    }

    let tripped = field_efvm_solver::unusable_state(&app).is_some()
        || app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let visc = Viscosity::Sutherland;
    let pr = Prandtl::AIR;

    // The wall heat flux as the solver applies it.
    let walls = app.get_resource_ref::<WallFaceTemperatures>();
    let q_wall = match eos_choice {
        EosChoice::Equilibrium => {
            let cache = WallFluxCache::new(&*mesh, &state.u, None, &eq, &visc, pr, walls.as_deref());
            cache.boundary_profile(&*mesh, BoundarySide::XHi).mean_heat_into_wall()
        }
        EosChoice::ThermallyPerfect => {
            let cache = WallFluxCache::new(&*mesh, &state.u, None, &tp, &visc, pr, walls.as_deref());
            cache.boundary_profile(&*mesh, BoundarySide::XHi).mean_heat_into_wall()
        }
        EosChoice::Ideal => {
            let cache = WallFluxCache::new(&*mesh, &state.u, None, &cp, &visc, pr, walls.as_deref());
            cache.boundary_profile(&*mesh, BoundarySide::XHi).mean_heat_into_wall()
        }
    };

    // Stagnation plateau temperature a few cells off the wall (i = n - 6).
    let c_stag = mesh.idx(n - 6, 0, 0);
    let t_stag = match eos_choice {
        EosChoice::Equilibrium => eq.cons_to_prim(&state.u[c_stag]).t,
        EosChoice::ThermallyPerfect => tp.cons_to_prim(&state.u[c_stag]).t,
        EosChoice::Ideal => cp.cons_to_prim(&state.u[c_stag]).t,
    };

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    WallFluxResult {
        t_stag: measured(t_stag),
        q_wall: measured(q_wall),
        tripped,
    }
}

fn run_gate3(gates: &mut Vec<GateResult>) {
    // Reference fine run (N = 1200, HLLC, EquilibriumAir)
    let ref_run = run_high_temp_shock_tube(1200, EosChoice::Equilibrium, FluxChoice::Hllc);
    write_profile_csv(out_dir().join("g3_tube_eq_n1200.csv"), &ref_run.profile);

    // G3a: Multi-flux positivity and cross-flux agreement at N = 200
    let hllc = run_high_temp_shock_tube(200, EosChoice::Equilibrium, FluxChoice::Hllc);
    let rusanov = run_high_temp_shock_tube(200, EosChoice::Equilibrium, FluxChoice::Rusanov);
    let ausm = run_high_temp_shock_tube(200, EosChoice::Equilibrium, FluxChoice::Ausm);

    write_profile_csv(out_dir().join("g3_tube_eq_n200_hllc.csv"), &hllc.profile);
    write_profile_csv(out_dir().join("g3_tube_eq_n200_rusanov.csv"), &rusanov.profile);
    write_profile_csv(out_dir().join("g3_tube_eq_n200_ausm.csv"), &ausm.profile);

    let (h_r, h_p, h_t) = l1_rel_diff(&hllc.profile, &ref_run.profile);
    let (r_r, r_p, r_t) = l1_rel_diff(&rusanov.profile, &ref_run.profile);
    let (a_r, a_p, a_t) = l1_rel_diff(&ausm.profile, &ref_run.profile);

    let all_clean = !ref_run.tripped && !hllc.tripped && !rusanov.tripped && !ausm.tripped;
    let g3a_pass = all_clean && h_t < 0.035 && r_t < 0.045 && a_t < 0.035;
    gates.push(GateResult {
        id: "G3a_shock_tube_flux_positivity".into(),
        passed: g3a_pass,
        detail: format!(
            "N=200 vs N=1200 ref (6000K/10bar -> 300K/1bar): hllc L1(T,p,rho)=({:.2}%,{:.2}%,{:.2}%), rusanov=({:.2}%,{:.2}%,{:.2}%), ausm+=({:.2}%,{:.2}%,{:.2}%); positivity_clean={all_clean} (min_rho={:.3e}, min_p={:.3e})",
            100.0 * h_t,
            100.0 * h_p,
            100.0 * h_r,
            100.0 * r_t,
            100.0 * r_p,
            100.0 * r_r,
            100.0 * a_t,
            100.0 * a_p,
            100.0 * a_r,
            hllc.min_rho.min(rusanov.min_rho).min(ausm.min_rho),
            hllc.min_p.min(rusanov.min_p).min(ausm.min_p),
        ),
    });

    // G3b: Grid convergence N = 100, 200, 400 vs N = 1200
    let n100 = run_high_temp_shock_tube(100, EosChoice::Equilibrium, FluxChoice::Hllc);
    let n400 = run_high_temp_shock_tube(400, EosChoice::Equilibrium, FluxChoice::Hllc);
    write_profile_csv(out_dir().join("g3_tube_eq_n400_hllc.csv"), &n400.profile);

    let (e100_r, e100_p, e100_t) = l1_rel_diff(&n100.profile, &ref_run.profile);
    let (e200_r, e200_p, e200_t) = (h_r, h_p, h_t);
    let (e400_r, e400_p, e400_t) = l1_rel_diff(&n400.profile, &ref_run.profile);

    let g3b_pass = !n100.tripped
        && !n400.tripped
        && e400_t < e200_t
        && e200_t < e100_t
        && e400_r < e200_r
        && e200_r < e100_r
        && e400_t < 0.020;
    gates.push(GateResult {
        id: "G3b_shock_tube_grid_convergence".into(),
        passed: g3b_pass,
        detail: format!(
            "HLLC L1_T: {:.2}% -> {:.2}% -> {:.2}%; L1_p: {:.2}% -> {:.2}% -> {:.2}%; L1_rho: {:.2}% -> {:.2}% -> {:.2}% (N=100,200,400)",
            100.0 * e100_t,
            100.0 * e200_t,
            100.0 * e400_t,
            100.0 * e100_p,
            100.0 * e200_p,
            100.0 * e400_p,
            100.0 * e100_r,
            100.0 * e200_r,
            100.0 * e400_r,
        ),
    });

    // G3c: Real-gas sensitivity vs IdealGas and ThermallyPerfectGas
    let tp_run = run_high_temp_shock_tube(200, EosChoice::ThermallyPerfect, FluxChoice::Hllc);
    let cp_run = run_high_temp_shock_tube(200, EosChoice::Ideal, FluxChoice::Hllc);
    write_profile_csv(out_dir().join("g3_tube_tp_n200_hllc.csv"), &tp_run.profile);
    write_profile_csv(out_dir().join("g3_tube_cp_n200_hllc.csv"), &cp_run.profile);

    let (diff_cp_r, _, diff_cp_t) = l1_rel_diff(&cp_run.profile, &hllc.profile);
    let (diff_tp_r, _, diff_tp_t) = l1_rel_diff(&tp_run.profile, &hllc.profile);
    let g3c_pass = !hllc.tripped
        && !tp_run.tripped
        && !cp_run.tripped
        && diff_cp_t > 0.02
        && diff_tp_t > 0.02
        && diff_cp_r > 0.10;
    gates.push(GateResult {
        id: "G3c_shock_tube_real_gas_sensitivity".into(),
        passed: g3c_pass,
        detail: format!(
            "Separation from EquilibriumAir: IdealGas L1_T={:.2}% (>2%), L1_rho={:.2}% (>10%); ThermallyPerfectGas L1_T={:.2}% (>2%), L1_rho={:.2}%",
            100.0 * diff_cp_t,
            100.0 * diff_cp_r,
            100.0 * diff_tp_t,
            100.0 * diff_tp_r,
        ),
    });

    // G3d: Viscous isothermal-wall heat flux via WallFluxCache
    let wf_eq = run_stagnation_wall_heatflux(EosChoice::Equilibrium);
    let wf_tp = run_stagnation_wall_heatflux(EosChoice::ThermallyPerfect);
    let wf_cp = run_stagnation_wall_heatflux(EosChoice::Ideal);

    let mut wf_csv = File::create(out_dir().join("g3_wall_heatflux.csv")).unwrap();
    writeln!(wf_csv, "eos,T_stag_K,q_wall_W_m2,tripped").unwrap();
    for (choice, res) in [
        (EosChoice::Equilibrium, &wf_eq),
        (EosChoice::ThermallyPerfect, &wf_tp),
        (EosChoice::Ideal, &wf_cp),
    ] {
        writeln!(
            wf_csv,
            "{},{:.3},{:.3},{}",
            choice.label(),
            res.t_stag,
            res.q_wall,
            res.tripped
        )
        .unwrap();
    }

    let g3d_pass = !wf_eq.tripped
        && !wf_tp.tripped
        && !wf_cp.tripped
        && wf_eq.q_wall > 0.0
        && wf_eq.q_wall.is_finite()
        && wf_eq.t_stag < 0.75 * wf_cp.t_stag
        && wf_eq.t_stag < wf_tp.t_stag;
    gates.push(GateResult {
        id: "G3d_viscous_wall_heatflux".into(),
        passed: g3d_pass,
        detail: format!(
            "T_stag: eq={:.1} K vs tp={:.1} K vs cp={:.1} K; q_wall: eq={:.3e} vs tp={:.3e} vs cp={:.3e} W/m^2; clean={}",
            wf_eq.t_stag,
            wf_tp.t_stag,
            wf_cp.t_stag,
            wf_eq.q_wall,
            wf_tp.q_wall,
            wf_cp.q_wall,
            !wf_eq.tripped && !wf_tp.tripped && !wf_cp.tripped
        ),
    });

    let _ = R_AIR_RP1181;
    let _ = FluxChoice::Hllc.label();
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let case_filter = args
        .windows(2)
        .find(|w| w[0] == "--case")
        .map(|w| w[1].as_str());

    let mut gates = Vec::new();
    match case_filter {
        Some("g1") => run_gate1(&mut gates),
        Some("g2") => run_gate2(&mut gates),
        Some("g3") => run_gate3(&mut gates),
        None => {
            run_gate1(&mut gates);
            run_gate2(&mut gates);
            run_gate3(&mut gates);
        }
        Some(other) => {
            eprintln!("Unknown --case '{other}'. Expected one of: g1, g2, g3");
            std::process::exit(2);
        }
    }

    let suffix = case_filter.unwrap_or("all");
    let mut summary = File::create(out_dir().join(format!("gates_{suffix}.csv"))).unwrap();
    writeln!(summary, "gate,verdict,detail").unwrap();

    let mut n_pass = 0usize;
    println!("=== bench_equilibrium_air ({suffix}) ===");
    for g in &gates {
        let tag = if g.passed { "PASS" } else { "FAIL" };
        if g.passed {
            n_pass += 1;
        }
        println!("[{tag}] {}: {}", g.id, g.detail);
        writeln!(summary, "{},{tag},\"{}\"", g.id, g.detail.replace('"', "'")).unwrap();
    }
    println!("=== Result: {n_pass}/{} PASS ===", gates.len());

    if n_pass != gates.len() {
        std::process::exit(1);
    }
}
