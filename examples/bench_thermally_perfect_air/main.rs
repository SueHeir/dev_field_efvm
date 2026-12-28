//! Validation benchmark for [`ThermallyPerfectGas`] (NASA/TP-2002-211556 air)
//! across three physical gates:
//!
//! - **G1**: High-temperature 1-D shock tube (`T_L = 3000 K`, `p_L = 10 bar`
//!   into `T_R = 300 K`, `p_R = 1 bar`) vs [`ExactRiemannTp`], including mesh
//!   refinement (`N = 100, 200, 400`), multi-flux check (`Hllc`, `Rusanov`,
//!   `AusmPlusUp`), positivity tripwire, and calorically-perfect control.
//! - **G2**: High-temperature 1-D piston-driven normal shock (`M_1 = 6.0`,
//!   `T_1 = 300 K`, `p_1 = 1000 Pa`) vs [`normal_shock_thermally_perfect`] and
//!   calorically-perfect NACA 1135 control (`T_2,TP < T_2,CP`,
//!   `rho_2,TP > rho_2,CP`).
//! - **G3**: High-temperature viscous isothermal-wall heating trend vs
//!   calorically perfect:
//!   - **G3a**: Steady compressible Couette flow (`M = 10`, `T_w = 300 K`,
//!     Sutherland viscosity, `Pr = 0.72`) vs exact thermally-perfect
//!     Crocco-Busemann integral (`T_max,TP < T_max,CP`, `q_w,TP < q_w,CP`).
//!   - **G3b**: Unsteady `M = 6` reflected-shock stagnation end-wall against
//!     an `IsothermalWall::stationary(300.0)` (`T_stag,TP < T_stag,CP`, finite
//!     wall heat flux and clean positivity).

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;

use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, SlipWall, SupersonicInflow,
    SupersonicOutflow,
};
use field_efvm_eos::gasdynamics::{
    normal_shock_p_ratio, normal_shock_rho_ratio, normal_shock_t_ratio,
};
use field_efvm_eos::{
    normal_shock_thermally_perfect, sutherland_viscosity, thermal_conductivity_cp, Eos,
    ExactRiemannTp, IdealGas, Prandtl, ThermallyPerfectGas, Viscosity,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityTripwire,
    PositivityTripwirePlugin, SlopeLimiter, SolverConfig, SolverPlugin, SolverState,
    ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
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

struct GateResult {
    id: &'static str,
    passed: bool,
    detail: String,
}

fn out_dir() -> PathBuf {
    let dir = PathBuf::from("examples/bench_thermally_perfect_air/out");
    fs::create_dir_all(&dir).expect("create bench out dir");
    dir
}

// ─── G1: High-temperature 1-D shock tube ─────────────────────────────────────

struct ShockTubeMetrics {
    l1_rho_rel: f64,
    l1_p_rel: f64,
    l1_t_rel: f64,
    tripped: bool,
    profile: Vec<(f64, f64, f64, f64, f64)>, // (x, rho, u, p, T)
}

fn run_shock_tube(
    n: usize,
    thermally_perfect: bool,
    flux: FluxChoice,
    exact: &ExactRiemannTp,
) -> ShockTubeMetrics {
    let t_end = 2.5e-4;
    let x0 = 0.5;
    let p_l = 1.0e6;
    let t_l = 3000.0;
    let p_r = 1.0e5;
    let t_r = 300.0;

    let air_tp = ThermallyPerfectGas::air();
    let air_cp = IdealGas::air();

    let (u_l, u_r) = if thermally_perfect {
        let r = air_tp.r_gas();
        let rho_l = p_l / (r * t_l);
        let rho_r = p_r / (r * t_r);
        (
            air_tp.prim_to_cons(&PrimVar::new(rho_l, 0.0, 0.0, 0.0, p_l, t_l)),
            air_tp.prim_to_cons(&PrimVar::new(rho_r, 0.0, 0.0, 0.0, p_r, t_r)),
        )
    } else {
        let r = air_cp.r_gas();
        let rho_l = p_l / (r * t_l);
        let rho_r = p_r / (r * t_r);
        (
            air_cp.prim_to_cons(&PrimVar::new(rho_l, 0.0, 0.0, 0.0, p_l, t_l)),
            air_cp.prim_to_cons(&PrimVar::new(rho_r, 0.0, 0.0, 0.0, p_r, t_r)),
        )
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

    if thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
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

    let time = app.get_resource_ref::<SolverState>().unwrap().time;
    let tripped = field_efvm_solver::unusable_state(&app).is_some()
        || app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    let mut err_rho = 0.0;
    let mut err_p = 0.0;
    let mut err_t = 0.0;
    let mut profile = Vec::with_capacity(n);

    for i in 0..n {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        let prim = if thermally_perfect {
            air_tp.cons_to_prim(&state.u[c])
        } else {
            air_cp.cons_to_prim(&state.u[c])
        };
        let ex = exact.sample((x - x0) / time);
        err_rho += (prim.rho - ex.rho).abs() * dx;
        err_p += (prim.p - ex.p).abs() * dx;
        err_t += (prim.t - ex.t).abs() * dx;
        let [rho, u, p, t] = [prim.rho, prim.u, prim.p, prim.t].map(measured);
        profile.push((x, rho, u, p, t));
    }

    ShockTubeMetrics {
        l1_rho_rel: measured(err_rho / exact.right.rho),
        l1_p_rel: measured(err_p / p_l),
        l1_t_rel: measured(err_t / t_l),
        tripped,
        profile,
    }
}

// ─── G2: High-temperature 1-D piston-driven normal shock (M1 = 6.0) ──────────

struct NormalShockMetrics {
    rho_ratio: f64,
    p_ratio: f64,
    t_ratio: f64,
    t2: f64,
    tripped: bool,
}

fn run_piston_normal_shock(m1: f64, thermally_perfect: bool) -> NormalShockMetrics {
    let n = 200usize;
    let p1 = 1000.0;
    let t1 = 300.0;
    let air_tp = ThermallyPerfectGas::air();
    let air_cp = IdealGas::air();

    let (rho1, u_p, w_shock, u_in) = if thermally_perfect {
        let r = air_tp.r_gas();
        let rho1 = p1 / (r * t1);
        let a1 = air_tp.sound_speed_at(t1);
        let u1 = m1 * a1;
        let sh = normal_shock_thermally_perfect(&air_tp, p1, t1, u1);
        let u_p = u1 - sh.u2;
        let u_in = air_tp.prim_to_cons(&PrimVar::new(rho1, -u_p, 0.0, 0.0, p1, t1));
        (rho1, u_p, sh.u2, u_in)
    } else {
        let r = air_cp.r_gas();
        let rho1 = p1 / (r * t1);
        let a1 = (air_cp.gamma * r * t1).sqrt();
        let u1 = m1 * a1;
        let rho_ratio = normal_shock_rho_ratio(m1, air_cp.gamma);
        let u2 = u1 / rho_ratio;
        let u_p = u1 - u2;
        let u_in = air_cp.prim_to_cons(&PrimVar::new(rho1, -u_p, 0.0, 0.0, p1, t1));
        (rho1, u_p, u2, u_in)
    };

    let t_end = 0.55 / w_shock;
    let dx = 1.0 / n as f64;
    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::XLo, SlipWall);
    bcs.set(
        BoundarySide::XHi,
        SupersonicInflow {
            rho: rho1,
            u: -u_p,
            v: 0.0,
            w: 0.0,
            p: p1,
        },
    );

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
    .add_plugins(CfdStatePlugin::new(move |_| u_in));

    if thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
    }

    app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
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

    // Average post-shock plateau in x ∈ [0.15, 0.40] (away from x=0 wall-heating
    // cell and away from the shock front near x=0.55).
    let mut rho_sum = 0.0;
    let mut p_sum = 0.0;
    let mut t_sum = 0.0;
    let mut count = 0usize;
    for i in 0..n {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        if (0.15..=0.40).contains(&x) {
            let prim = if thermally_perfect {
                air_tp.cons_to_prim(&state.u[c])
            } else {
                air_cp.cons_to_prim(&state.u[c])
            };
            rho_sum += prim.rho;
            p_sum += prim.p;
            t_sum += prim.t;
            count += 1;
        }
    }
    let inv_n = 1.0 / count as f64;
    let rho2 = rho_sum * inv_n;
    let p2 = p_sum * inv_n;
    let t2 = t_sum * inv_n;

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    NormalShockMetrics {
        rho_ratio: measured(rho2 / rho1),
        p_ratio: measured(p2 / p1),
        t_ratio: measured(t2 / t1),
        t2: measured(t2),
        tripped,
    }
}

// ─── G3a: Exact compressible Couette flow (M = 10, Sutherland, Pr = 0.72) ────

/// Exact steady compressible Couette solution with symmetric isothermal walls
/// at `t_wall`, top wall speed `u_top`, height `h_chan`, Sutherland viscosity,
/// and constant `Pr`:
///   Crocco-Busemann: `h(u) = h(t_wall) + 0.5 * Pr * u * (u_top - u)`
///   Shear stress:    `tau_w = (1/H) ∫_0^{u_top} mu(T(u)) du`
///   Wall heat flux:  `q_w = 0.5 * tau_w * u_top`
/// Returns `(t_max, q_wall)` [K, W/m²].
fn exact_couette(eos: &dyn Eos, t_wall: f64, u_top: f64, h_chan: f64, pr: Prandtl) -> (f64, f64) {
    let h_w = eos.enthalpy(t_wall);
    let h_max = h_w + 0.125 * pr.0 * u_top * u_top;
    // Invert h(T) = h_max by bisection on [t_wall, 6000 K].
    let invert_h = |h_target: f64| -> f64 {
        let mut lo = t_wall;
        let mut hi = 6000.0;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if eos.enthalpy(mid) < h_target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let t_max = invert_h(h_max);
    // Midpoint quadrature for ∫_0^{u_top} mu(T(u)) du (2000 intervals => < 1e-9).
    let n_q = 2000usize;
    let du = u_top / n_q as f64;
    let mut integral = 0.0;
    for i in 0..n_q {
        let u = (i as f64 + 0.5) * du;
        let h_u = h_w + 0.5 * pr.0 * u * (u_top - u);
        let t_u = invert_h(h_u);
        integral += sutherland_viscosity(t_u) * du;
    }
    let tau_w = integral / h_chan;
    let q_w = 0.5 * tau_w * u_top;
    (t_max, q_w)
}

struct CouetteMetrics {
    t_max: f64,
    q_wall: f64,
    tripped: bool,
}

fn run_couette(thermally_perfect: bool, t_wall: f64, u_top: f64, h_chan: f64) -> CouetteMetrics {
    let ny = 32usize;
    let dy = h_chan / ny as f64;
    let p_init = 1000.0; // Low pressure => Re ~ O(100), fast diffusive convergence!
    let air_tp = ThermallyPerfectGas::air();
    let air_cp = IdealGas::air();
    let pr = Prandtl::AIR;
    let visc = Viscosity::Sutherland;

    let air_tp_init = air_tp.clone();
    let init_fn = move |pos: [f64; 3]| -> ConsVar {
        let eta = (pos[1] / h_chan).clamp(0.0, 1.0);
        let u = u_top * eta;
        // Start near the Crocco-Busemann parabola so convergence to steady state is fast.
        let t_guess = t_wall + 0.5 * pr.0 * u * (u_top - u) / 1100.0;
        if thermally_perfect {
            let rho = p_init / (air_tp_init.r_gas() * t_guess);
            air_tp_init.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p_init, t_guess))
        } else {
            let rho = p_init / (air_cp.r_gas() * t_guess);
            air_cp.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p_init, t_guess))
        }
    };

    let mut bcs = BoundaryRegistry::default()
        .with_axis(0, SupersonicOutflow)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::YLo, IsothermalWall::stationary(t_wall));
    bcs.set(BoundarySide::YHi, IsothermalWall::moving(t_wall, [u_top, 0.0, 0.0]));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 2,
            ny,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [2.0 * dy, h_chan, dy],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(init_fn));

    if thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
    }

    app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    // March to steady state (diffusive timescale tau_d ~ rho H^2 / mu ~ 5e-4 s).
    let mut prev_t_mid = 0.0;
    for step in 1..=25_000usize {
        for _ in 0..3 {
            app.run();
        }
        if field_efvm_solver::unusable_state(&app).is_some() {
            break;
        }
        if step % 500 == 0 {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let c_mid = mesh.idx(0, ny / 2, 0);
            let t_mid = if thermally_perfect {
                air_tp.temperature(&state.u[c_mid])
            } else {
                air_cp.temperature(&state.u[c_mid])
            };
            if step >= 2000 && (t_mid - prev_t_mid).abs() < 1e-5 * t_mid {
                break;
            }
            prev_t_mid = t_mid;
        }
    }

    let tripped = field_efvm_solver::unusable_state(&app).is_some()
        || app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let mut t_max = 0.0_f64;
    for j in 0..ny {
        let c = mesh.idx(0, j, 0);
        let t = if thermally_perfect {
            air_tp.temperature(&state.u[c])
        } else {
            air_cp.temperature(&state.u[c])
        };
        t_max = t_max.max(t);
    }

    // Bottom wall heat flux into wall: q_w = k_face * (T_0 - T_wall) / (0.5 * dy).
    let c0 = mesh.idx(0, 0, 0);
    let t0 = if thermally_perfect {
        air_tp.temperature(&state.u[c0])
    } else {
        air_cp.temperature(&state.u[c0])
    };
    let t_g = (2.0 * t_wall - t0).max(0.1 * t_wall);
    let eos: &dyn Eos = if thermally_perfect { &air_tp } else { &air_cp };
    let k0 = thermal_conductivity_cp(visc.mu(t0), eos.cp(t0), pr);
    let kg = thermal_conductivity_cp(visc.mu(t_g), eos.cp(t_g), pr);
    let k_face = 0.5 * (k0 + kg);
    let q_wall = k_face * (t0 - t_g) / dy;

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    CouetteMetrics {
        t_max: measured(t_max),
        q_wall: measured(q_wall),
        tripped,
    }
}

// ─── G3b: Unsteady M=6 viscous reflected-shock stagnation end-wall ───────────

struct StagnationEndWallMetrics {
    t_stag: f64,
    q_wall: f64,
    tripped: bool,
}

fn run_stagnation_end_wall(thermally_perfect: bool) -> StagnationEndWallMetrics {
    let n = 160usize;
    let length = 0.04; // 4 cm shock-tube end-wall domain
    let dx = length / n as f64;
    let p1 = 2000.0;
    let t1 = 300.0;
    let t_wall = 300.0;
    let u_p = 1750.0; // Same inflow velocity for both TP and CP (~M1 = 6 shock)
    let t_end = 4.0e-5; // Shock moves ~1.4 cm from end-wall

    let air_tp = ThermallyPerfectGas::air();
    let air_cp = IdealGas::air();
    let pr = Prandtl::AIR;
    let visc = Viscosity::Sutherland;

    let (rho1, u_in) = if thermally_perfect {
        let rho1 = p1 / (air_tp.r_gas() * t1);
        (
            rho1,
            air_tp.prim_to_cons(&PrimVar::new(rho1, -u_p, 0.0, 0.0, p1, t1)),
        )
    } else {
        let rho1 = p1 / (air_cp.r_gas() * t1);
        (
            rho1,
            air_cp.prim_to_cons(&PrimVar::new(rho1, -u_p, 0.0, 0.0, p1, t1)),
        )
    };

    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::XLo, IsothermalWall::stationary(t_wall));
    bcs.set(
        BoundarySide::XHi,
        SupersonicInflow {
            rho: rho1,
            u: -u_p,
            v: 0.0,
            w: 0.0,
            p: p1,
        },
    );

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [length, dx, dx],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| u_in));

    if thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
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
    let eos: &dyn Eos = if thermally_perfect { &air_tp } else { &air_cp };

    // Post-shock stagnant plateau temperature outside thermal boundary layer (x ∈ [0.004, 0.009]).
    let mut t_sum = 0.0;
    let mut count = 0usize;
    for i in 0..n {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        if (0.004..=0.009).contains(&x) {
            t_sum += eos.temperature(&state.u[c]);
            count += 1;
        }
    }
    let t_stag = t_sum / count as f64;

    // Conductive heat flux into the cold isothermal end-wall at x = 0.
    let c0 = mesh.idx(0, 0, 0);
    let t0 = eos.temperature(&state.u[c0]);
    let t_g = (2.0 * t_wall - t0).max(0.1 * t_wall);
    let k0 = thermal_conductivity_cp(visc.mu(t0), eos.cp(t0), pr);
    let kg = thermal_conductivity_cp(visc.mu(t_g), eos.cp(t_g), pr);
    let q_wall = 0.5 * (k0 + kg) * (t0 - t_g) / dx;

    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    StagnationEndWallMetrics {
        t_stag: measured(t_stag),
        q_wall: measured(q_wall),
        tripped,
    }
}

fn main() {
    let dir = out_dir();
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .or_else(|_| fs::read_to_string("/etc/hostname").map(|s| s.trim().to_string()))
        .unwrap_or_else(|_| "unknown".into());
    println!("=== bench_thermally_perfect_air (host={host}) ===");

    let air_tp = ThermallyPerfectGas::air();
    let air_cp = IdealGas::air();
    let mut gates: Vec<GateResult> = Vec::new();

    // ── G1: High-temperature 1-D shock tube ──────────────────────────────────
    let p_l = 1.0e6;
    let t_l = 3000.0;
    let p_r = 1.0e5;
    let t_r = 300.0;
    let r_tp = air_tp.r_gas();
    let exact_st = ExactRiemannTp::solve(
        air_tp.clone(),
        p_l / (r_tp * t_l),
        0.0,
        p_l,
        p_r / (r_tp * t_r),
        0.0,
        p_r,
    );

    let st_100 = run_shock_tube(100, true, FluxChoice::Hllc, &exact_st);
    let st_200 = run_shock_tube(200, true, FluxChoice::Hllc, &exact_st);
    let st_400 = run_shock_tube(400, true, FluxChoice::Hllc, &exact_st);
    let st_rus = run_shock_tube(200, true, FluxChoice::Rusanov, &exact_st);
    let st_ausm = run_shock_tube(200, true, FluxChoice::Ausm, &exact_st);
    let st_cp = run_shock_tube(400, false, FluxChoice::Hllc, &exact_st);

    // Save N=400 shock tube profiles (TP, CP, exact) for plotting.
    {
        let mut f = File::create(dir.join("shock_tube_400.csv")).unwrap();
        writeln!(f, "x,rho_tp,u_tp,p_tp,t_tp,rho_cp,t_cp,rho_ex,u_ex,p_ex,t_ex").unwrap();
        let t_end = 2.5e-4;
        for (tp_row, cp_row) in st_400.profile.iter().zip(st_cp.profile.iter()) {
            let ex = exact_st.sample((tp_row.0 - 0.5) / t_end);
            writeln!(
                f,
                "{:.6},{:.6},{:.6},{:.2},{:.3},{:.6},{:.3},{:.6},{:.6},{:.2},{:.3}",
                tp_row.0, tp_row.1, tp_row.2, tp_row.3, tp_row.4, cp_row.1, cp_row.4, ex.rho, ex.u,
                ex.p, ex.t
            )
            .unwrap();
        }
    }

    let g1a_pass =
        st_400.l1_t_rel < 0.025 && st_400.l1_p_rel < 0.025 && st_400.l1_rho_rel < 0.035;
    gates.push(GateResult {
        id: "G1a_shock_tube_accuracy",
        passed: g1a_pass,
        detail: format!(
            "N=400 HLLC TP: L1_T={:.3}% (<2.5%), L1_p={:.3}% (<2.5%), L1_rho={:.3}% (<3.5%)",
            100.0 * st_400.l1_t_rel,
            100.0 * st_400.l1_p_rel,
            100.0 * st_400.l1_rho_rel,
        ),
    });

    let g1b_pass = st_400.l1_t_rel < st_200.l1_t_rel
        && st_200.l1_t_rel < st_100.l1_t_rel
        && st_400.l1_rho_rel < st_200.l1_rho_rel
        && st_200.l1_rho_rel < st_100.l1_rho_rel;
    gates.push(GateResult {
        id: "G1b_shock_tube_refinement",
        passed: g1b_pass,
        detail: format!(
            "L1_T: N100={:.3}% -> N200={:.3}% -> N400={:.3}%",
            100.0 * st_100.l1_t_rel,
            100.0 * st_200.l1_t_rel,
            100.0 * st_400.l1_t_rel,
        ),
    });

    let g1c_clean = !st_100.tripped
        && !st_200.tripped
        && !st_400.tripped
        && !st_rus.tripped
        && !st_ausm.tripped;
    let g1c_pass = g1c_clean
        && st_rus.l1_t_rel < 0.04
        && st_ausm.l1_t_rel < 0.04;
    gates.push(GateResult {
        id: "G1c_riemann_solvers_and_positivity",
        passed: g1c_pass,
        detail: format!(
            "N=200 L1_T: {}={:.3}%, {}={:.3}%, {}={:.3}%; positivity {}",
            FluxChoice::Hllc.label(),
            100.0 * st_200.l1_t_rel,
            FluxChoice::Rusanov.label(),
            100.0 * st_rus.l1_t_rel,
            FluxChoice::Ausm.label(),
            100.0 * st_ausm.l1_t_rel,
            if g1c_clean { "clean" } else { "lost" },
        ),
    });

    let g1d_pass = !st_cp.tripped && st_cp.l1_t_rel > 0.02;
    gates.push(GateResult {
        id: "G1d_cp_control_sensitivity",
        passed: g1d_pass,
        detail: format!(
            "CP control N=400 vs exact TP: L1_T={:.3}% (>2.0% sensitivity)",
            100.0 * st_cp.l1_t_rel,
        ),
    });

    // ── G2: High-temperature 1-D normal shock jump (M1 = 6.0) ────────────────
    let m1 = 6.0;
    let sh_tp_ex = normal_shock_thermally_perfect(&air_tp, 1000.0, 300.0, m1 * air_tp.sound_speed_at(300.0));
    let sh_tp = run_piston_normal_shock(m1, true);
    let sh_cp = run_piston_normal_shock(m1, false);
    let cp_rho_ex = normal_shock_rho_ratio(m1, air_cp.gamma);
    let cp_p_ex = normal_shock_p_ratio(m1, air_cp.gamma);
    let cp_t_ex = normal_shock_t_ratio(m1, air_cp.gamma);

    let tp_rho_err = (sh_tp.rho_ratio - sh_tp_ex.rho_ratio).abs() / sh_tp_ex.rho_ratio;
    let tp_p_err = (sh_tp.p_ratio - sh_tp_ex.p_ratio).abs() / sh_tp_ex.p_ratio;
    let tp_t_err = (sh_tp.t_ratio - sh_tp_ex.t_ratio).abs() / sh_tp_ex.t_ratio;
    let g2a_pass = !sh_tp.tripped && tp_rho_err < 0.01 && tp_p_err < 0.01 && tp_t_err < 0.01;
    gates.push(GateResult {
        id: "G2a_normal_shock_tp_jump",
        passed: g2a_pass,
        detail: format!(
            "M=6 TP: rho2/rho1={:.4} (ex {:.4}, err {:.3}%), p2/p1={:.3} (ex {:.3}, err {:.3}%), T2/T1={:.4} (ex {:.4}, err {:.3}%)",
            sh_tp.rho_ratio, sh_tp_ex.rho_ratio, 100.0 * tp_rho_err,
            sh_tp.p_ratio, sh_tp_ex.p_ratio, 100.0 * tp_p_err,
            sh_tp.t_ratio, sh_tp_ex.t_ratio, 100.0 * tp_t_err,
        ),
    });

    let cp_rho_err = (sh_cp.rho_ratio - cp_rho_ex).abs() / cp_rho_ex;
    let cp_p_err = (sh_cp.p_ratio - cp_p_ex).abs() / cp_p_ex;
    let cp_t_err = (sh_cp.t_ratio - cp_t_ex).abs() / cp_t_ex;
    let g2b_pass = !sh_cp.tripped && cp_rho_err < 0.01 && cp_p_err < 0.01 && cp_t_err < 0.01;
    gates.push(GateResult {
        id: "G2b_normal_shock_cp_control",
        passed: g2b_pass,
        detail: format!(
            "M=6 CP: rho2/rho1={:.4} (ex {:.4}, err {:.3}%), T2/T1={:.4} (ex {:.4}, err {:.3}%)",
            sh_cp.rho_ratio, cp_rho_ex, 100.0 * cp_rho_err,
            sh_cp.t_ratio, cp_t_ex, 100.0 * cp_t_err,
        ),
    });

    let g2c_pass = sh_tp.t2 < 0.90 * sh_cp.t2 && sh_tp.rho_ratio > 1.10 * sh_cp.rho_ratio;
    gates.push(GateResult {
        id: "G2c_normal_shock_tp_vs_cp_trend",
        passed: g2c_pass,
        detail: format!(
            "M=6: T2_tp={:.1} K vs T2_cp={:.1} K ({:+.2}%); rho2/rho1_tp={:.3} vs cp={:.3} ({:+.2}%)",
            sh_tp.t2,
            sh_cp.t2,
            100.0 * (sh_tp.t2 - sh_cp.t2) / sh_cp.t2,
            sh_tp.rho_ratio,
            sh_cp.rho_ratio,
            100.0 * (sh_tp.rho_ratio - sh_cp.rho_ratio) / sh_cp.rho_ratio,
        ),
    });

    // ── G3a: High-speed compressible Couette flow (M = 10) ───────────────────
    let t_wall = 300.0;
    let u_top = 10.0 * air_tp.sound_speed_at(t_wall);
    let h_chan = 1.0e-3;
    let (ex_t_tp, ex_q_tp) = exact_couette(&air_tp, t_wall, u_top, h_chan, Prandtl::AIR);
    let (_ex_t_cp, ex_q_cp) = exact_couette(&air_cp, t_wall, u_top, h_chan, Prandtl::AIR);
    let cou_tp = run_couette(true, t_wall, u_top, h_chan);
    let cou_cp = run_couette(false, t_wall, u_top, h_chan);

    let cou_t_err = (cou_tp.t_max - ex_t_tp).abs() / ex_t_tp;
    let cou_q_err = (cou_tp.q_wall - ex_q_tp).abs() / ex_q_tp;
    let g3a_pass = !cou_tp.tripped
        && !cou_cp.tripped
        && cou_t_err < 0.02
        && cou_q_err < 0.03
        && cou_tp.t_max < cou_cp.t_max
        && cou_tp.q_wall < cou_cp.q_wall;
    gates.push(GateResult {
        id: "G3a_couette_m10_wall_heatflux",
        passed: g3a_pass,
        detail: format!(
            "TP T_max={:.1} K (ex {:.1}, err {:.2}%) vs CP {:.1} K; TP q_w={:.1} W/m² (ex {:.1}, err {:.2}%) vs CP {:.1} W/m² (ex {:.1})",
            cou_tp.t_max, ex_t_tp, 100.0 * cou_t_err, cou_cp.t_max,
            cou_tp.q_wall, ex_q_tp, 100.0 * cou_q_err, cou_cp.q_wall, ex_q_cp,
        ),
    });

    // ── G3b: Reflected-shock stagnation end-wall heating (M ~ 6) ─────────────
    let stag_tp = run_stagnation_end_wall(true);
    let stag_cp = run_stagnation_end_wall(false);
    // In reflected-shock stagnation heating at fixed inflow speed U_p, TP air
    // has strictly lower stagnation temperature (~13% drop) while enthalpy-driven
    // wall heat flux remains finite, positive, and close to (within ~15% of) CP.
    let g3b_pass = !stag_tp.tripped
        && !stag_cp.tripped
        && stag_tp.t_stag < 0.90 * stag_cp.t_stag
        && stag_tp.q_wall > 0.0
        && stag_cp.q_wall > 0.0
        && (stag_tp.q_wall / stag_cp.q_wall > 0.85 && stag_tp.q_wall / stag_cp.q_wall < 1.15);
    gates.push(GateResult {
        id: "G3b_stagnation_endwall_heating_trend",
        passed: g3b_pass,
        detail: format!(
            "T_stag: TP={:.1} K vs CP={:.1} K ({:+.2}%); q_w: TP={:.3e} vs CP={:.3e} W/m² (ratio {:.4})",
            stag_tp.t_stag,
            stag_cp.t_stag,
            100.0 * (stag_tp.t_stag - stag_cp.t_stag) / stag_cp.t_stag,
            stag_tp.q_wall,
            stag_cp.q_wall,
            stag_tp.q_wall / stag_cp.q_wall,
        ),
    });

    // Write summary JSON for plotting and audit.
    {
        let mut f = File::create(dir.join("summary.json")).unwrap();
        writeln!(f, "{{").unwrap();
        writeln!(f, "  \"host\": \"{host}\",").unwrap();
        writeln!(f, "  \"g1_shock_tube\": {{").unwrap();
        writeln!(f, "    \"n100_l1_t\": {:.6}, \"n200_l1_t\": {:.6}, \"n400_l1_t\": {:.6},", st_100.l1_t_rel, st_200.l1_t_rel, st_400.l1_t_rel).unwrap();
        writeln!(f, "    \"n100_l1_rho\": {:.6}, \"n200_l1_rho\": {:.6}, \"n400_l1_rho\": {:.6},", st_100.l1_rho_rel, st_200.l1_rho_rel, st_400.l1_rho_rel).unwrap();
        writeln!(f, "    \"n400_cp_l1_t\": {:.6}", st_cp.l1_t_rel).unwrap();
        writeln!(f, "  }},").unwrap();
        writeln!(f, "  \"g2_normal_shock_m6\": {{").unwrap();
        writeln!(f, "    \"tp_rho_ratio\": {:.6}, \"tp_rho_exact\": {:.6},", sh_tp.rho_ratio, sh_tp_ex.rho_ratio).unwrap();
        writeln!(f, "    \"tp_t_ratio\": {:.6}, \"tp_t_exact\": {:.6},", sh_tp.t_ratio, sh_tp_ex.t_ratio).unwrap();
        writeln!(f, "    \"cp_rho_ratio\": {:.6}, \"cp_rho_exact\": {:.6},", sh_cp.rho_ratio, cp_rho_ex).unwrap();
        writeln!(f, "    \"cp_t_ratio\": {:.6}, \"cp_t_exact\": {:.6}", sh_cp.t_ratio, cp_t_ex).unwrap();
        writeln!(f, "  }},").unwrap();
        writeln!(f, "  \"g3_heating\": {{").unwrap();
        writeln!(f, "    \"couette_tp_tmax\": {:.3}, \"couette_tp_tmax_exact\": {:.3}, \"couette_cp_tmax\": {:.3},", cou_tp.t_max, ex_t_tp, cou_cp.t_max).unwrap();
        writeln!(f, "    \"couette_tp_qw\": {:.3}, \"couette_tp_qw_exact\": {:.3}, \"couette_cp_qw\": {:.3}, \"couette_cp_qw_exact\": {:.3},", cou_tp.q_wall, ex_q_tp, cou_cp.q_wall, ex_q_cp).unwrap();
        writeln!(f, "    \"stag_tp_t\": {:.3}, \"stag_cp_t\": {:.3}, \"stag_tp_qw\": {:.6e}, \"stag_cp_qw\": {:.6e}", stag_tp.t_stag, stag_cp.t_stag, stag_tp.q_wall, stag_cp.q_wall).unwrap();
        writeln!(f, "  }}").unwrap();
        writeln!(f, "}}").unwrap();
    }

    let mut all_pass = true;
    for g in &gates {
        let status = if g.passed { "PASS" } else { "FAIL" };
        println!("[{status}] {}: {}", g.id, g.detail);
        all_pass &= g.passed;
    }

    if all_pass {
        println!("ALL {} GATES PASSED.", gates.len());
    } else {
        eprintln!("ONE OR MORE GATES FAILED.");
        std::process::exit(1);
    }
}
