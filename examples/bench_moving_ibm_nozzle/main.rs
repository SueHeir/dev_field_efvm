//! Validation suite and descending-jet demo for prescribed-motion rigid-body
//! immersed boundaries and attached moving nozzle inflow patches
//! (`field_efvm_ibm::MovingBodyIbmPlugin` + `field_efvm_ibm::MovingNozzle`).
//!
//! Modes (`--mode <name>`):
//! - `galilean`: Gate 1 — Galilean invariance (translating cylinder in still
//!   gas vs stationary cylinder in uniform flow: drag `Cd` and azimuthal
//!   surface pressure `Cp(theta)`).
//! - `impulsive`: Gate 2 — Impulsively started translating cylinder at Re=40
//!   vs literature reference (`Cd = 1.52`, Dennis & Chang 1970; Fornberg 1980;
//!   Linnick & Fasel 2005).
//! - `budget`: Gate 3 — Global mass/momentum/energy budgets with a moving
//!   rigid body + active supersonic moving nozzle under both
//!   `NormalInterpolated` and `ConservativeRedistribute`.
//! - `positivity`: Gate 4 — Positivity with a hot underexpanded supersonic jet
//!   (`T0 = 2500 K, p_e/p_amb ~ 51`) into low-pressure ambient
//!   (`p_amb = 1000 Pa, T_amb = 220 K`), monitored every step by
//!   `PositivityTripwirePlugin`.
//! - `mpi`: Gate 5 — MPI rank-count invariance (`mpirun -np 1/2/4`, built with
//!   `--features mpi_uniform`) on a moving body with an active supersonic
//!   moving nozzle.
//! - `axisym`: Gate 6 — Axisymmetric `(r, z)` moving rigid body + downward
//!   supersonic moving nozzle over a flat ground wall (`field_efvm_axisym::AxisymmetricMesh`),
//!   verifying revolved surface area, exact 4-component discrete budget closure
//!   (including radial hoop-pressure source `∫ (p/r) dV`), circular-area nozzle
//!   mass-flow / gross-thrust rates, zero swirl, and strict positivity.
//! - `demo`: Descending vehicle with a downward supersonic underexpanded jet
//!   impinging on a flat wall, recording `.cfdmovie` and `demo_trajectory.csv`
//!   for 1080p MP4 rendering.

#![allow(clippy::needless_range_loop)]

use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin, SupersonicOutflow};
use field_efvm_eos::{Eos, EosResource, IdealGas, Viscosity};
use field_efvm_ibm::grass_mpi::{finalize_mpi, CommResource};
use field_efvm_ibm::{
    FreshCellPolicy, IbmBudget, MarkerForce, MovingBodies, MovingBodyIbmPlugin, MovingNozzle,
    MovingNozzleCells, MovingRigidBody, NozzleStateSpec, PrescribedMotion, RigidBodyShape,
};
use field_efvm_output::movie::{
    capture_movie_frame, finish_movie, MovieCadence, MovieConfig, MovieField, MovieMeta,
    MovieWriterPlugin,
};
use field_efvm_solver::positivity::{PositivityTripwire, PositivityTripwirePlugin};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask, SolidWallThermal};
use field_core::{
    BoundarySide, CommPlugin, FieldDefaultPlugins, FieldRegistry, FieldRegistryPlugin, FvMesh,
    HaloPeriodicity, StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use grass_app::prelude::*;
use std::fs;
use std::io::Write as _;
use std::path::PathBuf;
use std::time::Instant;

// ─── CLI argument parsing ────────────────────────────────────────────────────

struct Args {
    mode: String,
    out_dir: PathBuf,
    max_secs: f64,
    cells_per_d: usize,
    steps: Option<u64>,
    /// Gate 6 on a grid this many times as fine, for as many times the steps.
    refine: usize,
    demo_nx: usize,
    demo_ny: usize,
}

fn parse_args() -> Args {
    let mut mode = "budget".to_string();
    let mut out_dir = PathBuf::from("examples/bench_moving_ibm_nozzle/out");
    let mut max_secs = 600.0_f64;
    let mut cells_per_d = 20usize;
    let mut steps = None;
    let mut refine = 1usize;
    let mut demo_nx = 200usize;
    let mut demo_ny = 150usize;

    let argv: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--mode" => {
                i += 1;
                mode = argv[i].clone();
            }
            "--out" => {
                i += 1;
                out_dir = PathBuf::from(&argv[i]);
            }
            "--max-secs" => {
                i += 1;
                max_secs = argv[i].parse().expect("invalid --max-secs");
            }
            "--cells-per-d" => {
                i += 1;
                cells_per_d = argv[i].parse().expect("invalid --cells-per-d");
            }
            "--steps" => {
                i += 1;
                steps = Some(argv[i].parse().expect("invalid --steps"));
            }
            "--refine" => {
                i += 1;
                refine = argv[i].parse().expect("invalid --refine");
            }
            "--demo-nx" => {
                i += 1;
                demo_nx = argv[i].parse().expect("invalid --demo-nx");
            }
            "--demo-ny" => {
                i += 1;
                demo_ny = argv[i].parse().expect("invalid --demo-ny");
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    Args {
        mode,
        out_dir,
        max_secs,
        cells_per_d,
        steps,
        refine,
        demo_nx,
        demo_ny,
    }
}

fn host_arch() -> String {
    format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS)
}

/// Limit on the flow and thrust error of gates 3 and 6: the solver imposes both.
const IMPOSED_FLUX_TOLERANCE: f64 = 1e-6;

/// Relative error of the exit area that the solver gives the nozzle now.
fn exit_area_error(app: &App, exit_area: f64) -> f64 {
    let cells = app.get_resource_ref::<MovingNozzleCells>().unwrap();
    (cells.effective_area / exit_area - 1.0).abs()
}

fn run_one_full_step(app: &mut App, n_substeps: u8) {
    for _ in 0..n_substeps {
        app.run();
    }
}

// ─── Helper: azimuthal Cp(theta) around a 2-D cylinder ───────────────────────

fn sample_cylinder_cp(
    app: &App,
    center: [f64; 2],
    radius: f64,
    p_inf: f64,
    q_inf: f64,
    n_theta: usize,
) -> Vec<(f64, f64)> {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let eos = app.get_resource_ref::<EosResource>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let dx = mesh.spacing(0, 0);
    let offset = 1.25 * dx;
    let z_mid = mesh.cell_centroid(mesh.idx(0, 0, 0))[2];

    let mut out = Vec::with_capacity(n_theta);
    for it in 0..n_theta {
        let theta = 2.0 * std::f64::consts::PI * (it as f64 + 0.5) / n_theta as f64;
        let px = center[0] + (radius + offset) * theta.cos();
        let py = center[1] + (radius + offset) * theta.sin();
        let cp = if let Some(prim) =
            field_efvm_ibm::sample_fluid_trilinear(&*mesh, &state, &mask, &*eos.0, [px, py, z_mid])
        {
            (prim.p - p_inf) / q_inf
        } else {
            f64::NAN
        };
        out.push((theta, cp));
    }
    out
}

// ─── Gate 1: Galilean invariance ─────────────────────────────────────────────

fn run_galilean(args: &Args) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    let p_inf = 101_325.0;
    let t_inf = 300.0;
    let rho_inf = p_inf / (gas.r_gas * t_inf);
    let d = 0.2_f64;
    let r = 0.5 * d;
    let u_rel = 45.0_f64; // M ~ 0.13 (low-Mach viscous flow, fast convective time)
    let re = 20.0_f64;
    let mu = rho_inf * u_rel * d / re;
    let q_inf = 0.5 * rho_inf * u_rel * u_rel;

    let lx = 10.0 * d; // 2.0 m
    let ly = 6.0 * d; // 1.2 m
    let cpd = args.cells_per_d;
    let nx = 10 * cpd;
    let ny = 6 * cpd;
    let dx = lx / nx as f64;
    let lz = dx;

    // Convective travel distance = 3.0 * D (so moving body crosses 3*cpd = 60 cells!).
    let t_end = 3.0 * d / u_rel;

    type ArmOut = (f64, Vec<(f64, f64)>, Vec<(f64, f64)>, u64);
    let run_arm = |moving: bool| -> ArmOut {
        let arm_wall = Instant::now();
        let cfg = UniformMeshConfig {
            nx,
            ny,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [lx, ly, lz],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let periodicity = HaloPeriodicity::on([true, false, false]);
        let bcs = BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with(BoundarySide::YLo, SlipWall)
            .with(BoundarySide::YHi, SlipWall)
            .with(BoundarySide::ZLo, SlipWall)
            .with(BoundarySide::ZHi, SlipWall);

        let u_bg = if moving { 0.0 } else { u_rel };
        let init_cons = gas.prim_to_cons(&PrimVar::new(rho_inf, u_bg, 0.0, 0.0, p_inf, t_inf));

        let x_start = if moving { 6.5 * d } else { 3.5 * d };
        let motion = if moving {
            PrescribedMotion::ConstantVelocity {
                x0: [x_start, 0.5 * ly, 0.5 * lz],
                velocity: [-u_rel, 0.0, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            }
        } else {
            PrescribedMotion::Stationary {
                position: [x_start, 0.5 * ly, 0.5 * lz],
                angle_z: 0.0,
            }
        };
        let body = MovingRigidBody::new(0, RigidBodyShape::Cylinder2D { radius: r }, motion);

        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(UniformMeshPlugin::new(cfg).with_halo_periodicity(periodicity))
            .add_plugins(CfdStatePlugin::new(move |_| init_cons))
            .add_plugins(IdealGasPlugin)
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                viscous: true,
                fixed_dt: None,
            }))
            .add_plugins(
                MovingBodyIbmPlugin::new(vec![body], init_cons)
                    .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
                    .with_wall_thermal(SolidWallThermal::MovingAdiabatic)
                    .with_markers(128),
            );
        app.add_resource(Viscosity::Constant(mu));
        app.prepare();

        let n_theta = 72usize;
        let mut cd_trace = Vec::new();
        let mut cd_avg_sum = 0.0;
        let mut cd_avg_n = 0usize;
        let mut cp_sum = vec![0.0_f64; n_theta];
        let mut cp_cnt = vec![0usize; n_theta];
        let mut cp_thetas = vec![0.0_f64; n_theta];
        let mut step;
        loop {
            run_one_full_step(&mut app, 3);
            let (st, time) = {
                let sstate = app.get_resource_ref::<SolverState>().unwrap();
                (sstate.step, sstate.time)
            };
            step = st;
            let t_star = u_rel * time / d;
            let mf = *app.get_resource_ref::<MarkerForce>().unwrap();
            // Drag opposes body motion (in +x for both arms: flow is +x in static frame,
            // body moves -x in moving frame so fluid drag on body is +x in both frames!).
            let cd = mf.total()[0] / (q_inf * d * lz);
            if step % 10 == 0 || time >= t_end {
                cd_trace.push((t_star, cd));
            }
            if time >= 0.7 * t_end {
                cd_avg_sum += cd;
                cd_avg_n += 1;
                if step % 25 == 0 || time >= t_end {
                    let cpos = app.get_resource_ref::<MovingBodies>().unwrap().0[0].pose.position;
                    let sample = sample_cylinder_cp(&app, [cpos[0], cpos[1]], r, p_inf, q_inf, n_theta);
                    for (idx, &(th, val)) in sample.iter().enumerate() {
                        cp_thetas[idx] = th;
                        if val.is_finite() {
                            cp_sum[idx] += val;
                            cp_cnt[idx] += 1;
                        }
                    }
                }
            }
            if time >= t_end || arm_wall.elapsed().as_secs_f64() > args.max_secs * 0.48 {
                break;
            }
        }
        let cp_prof: Vec<(f64, f64)> = (0..n_theta)
            .map(|idx| {
                let avg = if cp_cnt[idx] > 0 {
                    cp_sum[idx] / cp_cnt[idx] as f64
                } else {
                    f64::NAN
                };
                (cp_thetas[idx], avg)
            })
            .collect();
        let cd_avg = cd_avg_sum / cd_avg_n.max(1) as f64;
        (cd_avg, cd_trace, cp_prof, step)
    };

    let (cd_static, trace_static, cp_static, steps_static) = run_arm(false);
    let (cd_moving, trace_moving, cp_moving, steps_moving) = run_arm(true);

    let cd_rel_diff = (cd_moving - cd_static).abs() / cd_static.abs().max(1e-12);
    let mut cp_sq = 0.0;
    let mut cp_max = 0.0_f64;
    let mut cp_n = 0usize;
    for (&(_, cs), &(_, cm)) in cp_static.iter().zip(cp_moving.iter()) {
        if cs.is_finite() && cm.is_finite() {
            cp_sq += (cm - cs) * (cm - cs);
            cp_max = cp_max.max(cs.abs());
            cp_n += 1;
        }
    }
    let cp_rms_rel = if cp_n > 0 && cp_max > 0.0 {
        (cp_sq / cp_n as f64).sqrt() / cp_max
    } else {
        f64::NAN
    };

    // Pre-declared gate bands:
    let band_cd = 0.05; // 5% relative drag agreement
    let band_cp = 0.05; // 5% normalized RMS Cp agreement
    let pass = cd_rel_diff <= band_cd && cp_rms_rel <= band_cp && cd_static > 0.5;

    // Write Cp profile CSV & Cd trace CSV for plotting.
    let mut cp_f = fs::File::create(args.out_dir.join("galilean_cp.csv")).unwrap();
    writeln!(cp_f, "theta_rad,cp_static,cp_moving").unwrap();
    for (&(th, cs), &(_, cm)) in cp_static.iter().zip(cp_moving.iter()) {
        writeln!(cp_f, "{th:.6},{cs:.8},{cm:.8}").unwrap();
    }
    let mut cd_f = fs::File::create(args.out_dir.join("galilean_cd_trace.csv")).unwrap();
    writeln!(cd_f, "arm,t_star,cd").unwrap();
    for &(ts, cd) in &trace_static {
        writeln!(cd_f, "static,{ts:.6},{cd:.8}").unwrap();
    }
    for &(ts, cd) in &trace_moving {
        writeln!(cd_f, "moving,{ts:.6},{cd:.8}").unwrap();
    }

    let json = format!(
        "{{\n  \"gate\": \"galilean\",\n  \"arch\": \"{}\",\n  \"cells_per_d\": {},\n  \"re\": {},\n  \"steps_static\": {},\n  \"steps_moving\": {},\n  \"cd_static\": {:.6},\n  \"cd_moving\": {:.6},\n  \"cd_rel_diff\": {:.6},\n  \"band_cd\": {:.4},\n  \"cp_rms_rel\": {:.6},\n  \"band_cp\": {:.4},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        cpd,
        re,
        steps_static,
        steps_moving,
        cd_static,
        cd_moving,
        cd_rel_diff,
        band_cd,
        cp_rms_rel,
        band_cp,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("galilean.json"), &json).unwrap();
    println!(
        "[galilean] Cd_static={cd_static:.4} Cd_moving={cd_moving:.4} rel_diff={:.2}% (band <= 5%) | Cp_rms_rel={:.2}% (band <= 5%) -> {}",
        100.0 * cd_rel_diff,
        100.0 * cp_rms_rel,
        if pass { "PASS" } else { "FAIL" }
    );
    pass
}

// ─── Gate 2: Impulsively started / translating cylinder at Re = 40 ───────────

fn run_impulsive(args: &Args) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    let p_inf = 101_325.0;
    let t_inf = 300.0;
    let rho_inf = p_inf / (gas.r_gas * t_inf);
    let d = 0.2_f64;
    let r = 0.5 * d;
    let u0 = 55.0_f64; // M ~ 0.158 (low-Mach incompressible regime, M^2 ~ 0.025)
    let re = 40.0_f64;
    let mu = rho_inf * u0 * d / re;
    let q_inf = 0.5 * rho_inf * u0 * u0;

    // Literature consensus for Re = 40 unconfined cylinder:
    // Dennis & Chang (1970): 1.522; Fornberg (1980): 1.498; Linnick & Fasel (2005): 1.54.
    let cd_ref = 1.52_f64;
    let band_cd = 0.15_f64; // 15% band accounting for finite blockage (D/Ly = 1/10) + ghost-cell IBM

    let lx = 14.0 * d; // 2.8 m
    let ly = 10.0 * d; // 2.0 m (blockage D/Ly = 0.10)
    let cpd = args.cells_per_d;
    let nx = 14 * cpd;
    let ny = 10 * cpd;
    let dx = lx / nx as f64;
    let lz = dx;

    // Travel 8 D (t* = U0 * t / D = 8.0), starting at x = 11 D -> finishing at x = 3 D.
    let t_end = 8.0 * d / u0;

    let cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with(BoundarySide::ZLo, SlipWall)
        .with(BoundarySide::ZHi, SlipWall);

    let init_cons = gas.prim_to_cons(&PrimVar::new(rho_inf, 0.0, 0.0, 0.0, p_inf, t_inf));
    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::Cylinder2D { radius: r },
        PrescribedMotion::ImpulsiveStart {
            x0: [11.0 * d, 0.5 * ly, 0.5 * lz],
            velocity: [-u0, 0.0, 0.0],
            t_start: 0.0,
        },
    );

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| init_cons))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], init_cons)
                .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
                .with_wall_thermal(SolidWallThermal::MovingAdiabatic)
                .with_markers(128),
        );
    app.add_resource(Viscosity::Constant(mu));
    app.prepare();

    let mut trace = Vec::new();
    let mut cd_early_sum = 0.0;
    let mut cd_early_n = 0usize;
    let mut cd_late_sum = 0.0;
    let mut cd_late_n = 0usize;
    let mut step;
    let mut t_star_final;

    loop {
        run_one_full_step(&mut app, 3);
        let (st, time) = {
            let sstate = app.get_resource_ref::<SolverState>().unwrap();
            (sstate.step, sstate.time)
        };
        step = st;
        let t_star = u0 * time / d;
        t_star_final = t_star;
        let mf = *app.get_resource_ref::<MarkerForce>().unwrap();
        let cd = mf.total()[0] / (q_inf * d * lz);
        if step % 15 == 0 || time >= t_end {
            trace.push((t_star, cd));
        }
        if (0.3..=1.0).contains(&t_star) {
            cd_early_sum += cd;
            cd_early_n += 1;
        }
        if t_star >= 6.0 {
            cd_late_sum += cd;
            cd_late_n += 1;
        }
        if time >= t_end || t0_wall.elapsed().as_secs_f64() > args.max_secs {
            break;
        }
    }

    let cd_early = cd_early_sum / cd_early_n.max(1) as f64;
    let cd_late = cd_late_sum / cd_late_n.max(1) as f64;
    let rel_err = (cd_late - cd_ref).abs() / cd_ref;
    let decayed = cd_early > cd_late;
    let pass = rel_err <= band_cd && decayed && t_star_final >= 6.5;

    let mut csv = fs::File::create(args.out_dir.join("impulsive_cd_trace.csv")).unwrap();
    writeln!(csv, "t_star,cd").unwrap();
    for &(ts, cd) in &trace {
        writeln!(csv, "{ts:.6},{cd:.8}").unwrap();
    }

    let json = format!(
        "{{\n  \"gate\": \"impulsive_re40\",\n  \"arch\": \"{}\",\n  \"cells_per_d\": {},\n  \"re\": {},\n  \"steps\": {},\n  \"t_star_final\": {:.4},\n  \"cd_early\": {:.6},\n  \"cd_late\": {:.6},\n  \"cd_ref\": {:.4},\n  \"rel_err\": {:.6},\n  \"band_cd\": {:.4},\n  \"decayed_from_impulsive_peak\": {},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        cpd,
        re,
        step,
        t_star_final,
        cd_early,
        cd_late,
        cd_ref,
        rel_err,
        band_cd,
        decayed,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("impulsive.json"), &json).unwrap();
    println!(
        "[impulsive] Re=40 t*={t_star_final:.2} Cd_early={cd_early:.4} Cd_late={cd_late:.4} vs ref={cd_ref:.2} (err={:.2}%, band <= 15%) -> {}",
        100.0 * rel_err,
        if pass { "PASS" } else { "FAIL" }
    );
    pass
}

// ─── Gate 3: Global mass/momentum/energy budgets with moving body + nozzle ───

/// Half-width of the gate 3 slit nozzle [m].
const BUDGET_NOZZLE_RADIUS: f64 = 0.10;
/// Descent speed of the gate 3 body [m/s].
const BUDGET_BODY_SPEED: f64 = 80.0;

/// Chamber state and exit Mach number of the gate 3 nozzle.
fn budget_nozzle_spec() -> NozzleStateSpec {
    NozzleStateSpec::TotalConditions {
        p0: 300_000.0,
        t0: 900.0,
        mach_exit: 1.5,
    }
}

/// Gate 3 nozzle with the given half-width [m].
fn budget_nozzle(radius: f64) -> MovingNozzle {
    MovingNozzle::new(0, [0.0, -0.20, 0.0], [0.0, -1.0, 0.0], radius, budget_nozzle_spec())
}

fn run_budget(args: &Args, noz: MovingNozzle) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    let p_amb = 50_000.0;
    let t_amb = 300.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    let noz_spec = budget_nozzle_spec();
    let n_steps = args.steps.unwrap_or(200);

    let run_policy = |policy: FreshCellPolicy, label: &str| {
        let cfg = UniformMeshConfig {
            nx: 48,
            ny: 48,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [2.0, 2.0, 0.05],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::XLo, SupersonicOutflow)
            .with(BoundarySide::XHi, SupersonicOutflow)
            .with(BoundarySide::YLo, SlipWall)
            .with(BoundarySide::YHi, SupersonicOutflow)
            .with(BoundarySide::ZLo, SlipWall)
            .with(BoundarySide::ZHi, SlipWall);

        let body = MovingRigidBody::new(
            0,
            RigidBodyShape::RoundedBox2D {
                half_extents: [0.25, 0.20],
                corner_radius: 0.05,
            },
            PrescribedMotion::ConstantVelocity {
                x0: [1.0, 1.35, 0.025],
                velocity: [0.0, -BUDGET_BODY_SPEED, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            },
        );

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(CfdStatePlugin::new(move |_| amb))
            .add_plugins(IdealGasPlugin)
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.35,
                viscous: false,
                fixed_dt: None,
            }))
            .add_plugins(
                MovingBodyIbmPlugin::new(vec![body], amb)
                    .with_nozzles(vec![noz.clone()])
                    .with_fresh_cell_policy(policy),
            );
        app.prepare();

        // Exit area of the specified slit, independent of the cells the solver picks.
        let dz = app.get_resource_ref::<UniformMesh>().unwrap().spacing(2, 0);
        let exit_area = 2.0 * BUDGET_NOZZLE_RADIUS * dz;

        let mut exit_area_err = 0.0_f64;
        for _ in 0..n_steps {
            exit_area_err = exit_area_err.max(exit_area_error(&app, exit_area));
            run_one_full_step(&mut app, 3);
        }

        let sim_time = app.get_resource_ref::<SolverState>().unwrap().time;
        let budget = *app.get_resource_ref::<IbmBudget>().unwrap();
        let err = budget.closure_error();
        let scale_m = budget.initial_fluid.rho.abs().max(1e-12);
        let scale_p = scale_m * 350.0;
        let scale_e = budget.initial_fluid.rho_e.abs().max(1e-12);

        let rel_err_rho = err.rho.abs() / scale_m;
        let rel_err_px = err.rho_u.abs() / scale_p;
        let rel_err_py = err.rho_v.abs() / scale_p;
        let rel_err_e = err.rho_e.abs() / scale_e;
        let max_closure_err = rel_err_rho.max(rel_err_px).max(rel_err_py).max(rel_err_e);

        // Compare measured nozzle mass injection rate against 1-D isentropic analytic
        // using world-frame speed (v_rel + |v_body_y|) at the Eulerian face.
        let (rho_e, p_e, _t_e, v_rel) = noz_spec.evaluate(&gas);
        let v_world_mag = v_rel + BUDGET_BODY_SPEED; // body descends in the direction of the jet
        let mdot_analytic = rho_e * v_world_mag * exit_area;
        let mdot_meas = budget.nozzle_flux.rho / sim_time.max(1e-15);
        let mdot_rel_err = (mdot_meas - mdot_analytic).abs() / mdot_analytic.max(1e-12);

        let thrust_analytic = (rho_e * v_world_mag * v_world_mag + p_e) * exit_area;
        let thrust_meas = -budget.nozzle_flux.rho_v / sim_time.max(1e-15);
        let thrust_rel_err = (thrust_meas - thrust_analytic).abs() / thrust_analytic.max(1e-12);

        let pass = max_closure_err <= 1e-11
            && mdot_rel_err <= 0.10
            && thrust_rel_err <= 0.15
            && exit_area_err <= 1e-9
            && mdot_rel_err <= IMPOSED_FLUX_TOLERANCE
            && thrust_rel_err <= IMPOSED_FLUX_TOLERANCE
            && budget.n_covered_total > 0
            && budget.n_fresh_total > 0;

        println!(
            "[budget:{label}] steps={n_steps} t={:.4e}s cov={} fresh={} | closure_max={:.2e} (<=1e-11) | mdot_err={:.2}% thrust_err={:.2}% exit_area_err={exit_area_err:.1e} -> {}",
            sim_time,
            budget.n_covered_total,
            budget.n_fresh_total,
            max_closure_err,
            100.0 * mdot_rel_err,
            100.0 * thrust_rel_err,
            if pass { "PASS" } else { "FAIL" }
        );
        (
            pass,
            max_closure_err,
            rel_err_rho,
            rel_err_px,
            rel_err_py,
            rel_err_e,
            mdot_meas,
            mdot_analytic,
            mdot_rel_err,
            thrust_meas,
            thrust_analytic,
            thrust_rel_err,
            budget.n_covered_total,
            budget.n_fresh_total,
            exit_area_err,
        )
    };

    let r_norm = run_policy(FreshCellPolicy::NormalInterpolated, "normal_interp");
    let r_cons = run_policy(FreshCellPolicy::ConservativeRedistribute, "conservative_redist");
    let pass = r_norm.0 && r_cons.0;

    let json = format!(
        "{{\n  \"gate\": \"budget\",\n  \"arch\": \"{}\",\n  \"steps\": {},\n  \"normal_interp\": {{\n    \"max_closure_err\": {:.3e},\n    \"rel_err_rho\": {:.3e},\n    \"rel_err_px\": {:.3e},\n    \"rel_err_py\": {:.3e},\n    \"rel_err_e\": {:.3e},\n    \"mdot_meas\": {:.6},\n    \"mdot_analytic\": {:.6},\n    \"mdot_rel_err\": {:.6},\n    \"thrust_meas\": {:.6},\n    \"thrust_analytic\": {:.6},\n    \"thrust_rel_err\": {:.6},\n    \"exit_area_rel_err\": {:.3e},\n    \"n_covered\": {},\n    \"n_fresh\": {},\n    \"pass\": {}\n  }},\n  \"conservative_redist\": {{\n    \"max_closure_err\": {:.3e},\n    \"rel_err_rho\": {:.3e},\n    \"rel_err_px\": {:.3e},\n    \"rel_err_py\": {:.3e},\n    \"rel_err_e\": {:.3e},\n    \"mdot_meas\": {:.6},\n    \"mdot_analytic\": {:.6},\n    \"mdot_rel_err\": {:.6},\n    \"thrust_meas\": {:.6},\n    \"thrust_analytic\": {:.6},\n    \"thrust_rel_err\": {:.6},\n    \"exit_area_rel_err\": {:.3e},\n    \"n_covered\": {},\n    \"n_fresh\": {},\n    \"pass\": {}\n  }},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        n_steps,
        r_norm.1, r_norm.2, r_norm.3, r_norm.4, r_norm.5,
        r_norm.6, r_norm.7, r_norm.8, r_norm.9, r_norm.10, r_norm.11, r_norm.14,
        r_norm.12, r_norm.13, r_norm.0,
        r_cons.1, r_cons.2, r_cons.3, r_cons.4, r_cons.5,
        r_cons.6, r_cons.7, r_cons.8, r_cons.9, r_cons.10, r_cons.11, r_cons.14,
        r_cons.12, r_cons.13, r_cons.0,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("budget.json"), &json).unwrap();
    pass
}

// ─── Gate 4: Positivity with hot jet into low-pressure ambient ───────────────

fn run_positivity(args: &Args) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    // Low-pressure cold ambient (Mars-like / high-altitude ambient):
    let p_amb = 1_000.0;
    let t_amb = 220.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    // Hot highly underexpanded supersonic jet: T0 = 2500 K, p0 = 400 kPa, M_e = 2.0
    // => p_e = 51.1 kPa (p_e / p_amb = 51.1), T_e = 1389 K (T_e / T_amb = 6.3).
    let noz_spec = NozzleStateSpec::TotalConditions {
        p0: 400_000.0,
        t0: 2500.0,
        mach_exit: 2.0,
    };
    let (_rho_e, p_e, t_e, v_rel) = noz_spec.evaluate(&gas);

    let cfg = UniformMeshConfig {
        nx: 80,
        ny: 80,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [4.0, 4.0, 0.05],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with(BoundarySide::ZLo, SlipWall)
        .with(BoundarySide::ZHi, SlipWall);

    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::RoundedBox2D {
            half_extents: [0.35, 0.25],
            corner_radius: 0.06,
        },
        PrescribedMotion::ConstantVelocity {
            x0: [2.0, 2.8, 0.025],
            velocity: [0.0, -40.0, 0.0],
            angle_z: 0.0,
            omega_z: 0.0,
        },
    );
    let noz = MovingNozzle::new(0, [0.0, -0.25, 0.0], [0.0, -1.0, 0.0], 0.12, noz_spec);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| amb))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.30,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], amb)
                .with_nozzles(vec![noz])
                .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated),
        )
        .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    let n_steps = args.steps.unwrap_or(400);
    for _ in 0..n_steps {
        run_one_full_step(&mut app, 3);
        if t0_wall.elapsed().as_secs_f64() > args.max_secs
            || field_efvm_solver::unusable_state(&app).is_some()
        {
            break;
        }
    }

    let (step_done, sim_time) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };
    let scan = app.get_resource_ref::<PositivityTripwire>().unwrap().0;
    let tripped = field_efvm_solver::unusable_state(&app).is_some() || scan.tripped();
    let budget = *app.get_resource_ref::<IbmBudget>().unwrap();
    let pass = !tripped && scan.min_rho() > 0.0 && scan.min_p() > 0.0 && budget.nozzle_flux.rho > 0.0;

    let json = format!(
        "{{\n  \"gate\": \"positivity_hot_jet\",\n  \"arch\": \"{}\",\n  \"steps\": {},\n  \"sim_time\": {:.6e},\n  \"p_exit_over_p_amb\": {:.2},\n  \"t_exit_K\": {:.2},\n  \"v_exit_rel\": {:.2},\n  \"tripped\": {},\n  \"min_rho\": {:.6e},\n  \"min_p\": {:.6e},\n  \"n_covered\": {},\n  \"n_fresh\": {},\n  \"nozzle_mass_injected\": {:.6e},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        step_done,
        sim_time,
        p_e / p_amb,
        t_e,
        v_rel,
        tripped,
        scan.min_rho(),
        scan.min_p(),
        budget.n_covered_total,
        budget.n_fresh_total,
        field_efvm_solver::nan_if_unusable(&app, budget.nozzle_flux.rho),
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("positivity.json"), &json).unwrap();
    println!(
        "[positivity] steps={} p_e/p_amb={:.1} T_e={:.0}K tripped={} min_rho={:.3e} min_p={:.3e} -> {}",
        step_done,
        p_e / p_amb,
        t_e,
        tripped,
        scan.min_rho(),
        scan.min_p(),
        if pass { "PASS" } else { "FAIL" }
    );
    pass
}

// ─── Gate 5: MPI rank invariance ─────────────────────────────────────────────

fn run_mpi(args: &Args) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    let p_amb = 50_000.0;
    let t_amb = 300.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    let cfg = UniformMeshConfig {
        nx: 32,
        ny: 32,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [2.0, 2.0, 0.05],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with(BoundarySide::ZLo, SlipWall)
        .with(BoundarySide::ZHi, SlipWall);

    // Body crosses the x=1.0 and y=1.0 MPI subdomain seams while moving & firing!
    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::RoundedBox2D {
            half_extents: [0.28, 0.22],
            corner_radius: 0.05,
        },
        PrescribedMotion::ConstantVelocity {
            x0: [1.05, 1.15, 0.025],
            velocity: [-40.0, -60.0, 0.0],
            angle_z: 0.0,
            omega_z: 0.0,
        },
    );
    let noz = MovingNozzle::new(
        0,
        [0.0, -0.22, 0.0],
        [0.0, -1.0, 0.0],
        0.10,
        NozzleStateSpec::TotalConditions {
            p0: 250_000.0,
            t0: 1000.0,
            mach_exit: 1.5,
        },
    );

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| amb))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], amb)
                .with_nozzles(vec![noz])
                .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated),
        );
    app.prepare();

    let n_steps = args.steps.unwrap_or(100);
    for _ in 0..n_steps {
        run_one_full_step(&mut app, 3);
    }

    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let rank = comm.rank();
    let size = comm.size();
    let (step_done, sim_time) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };
    let local_budget = *app.get_resource_ref::<IbmBudget>().unwrap();
    let global_budget = local_budget.all_reduce(&*comm.0);

    // Also compute global L2 norm of fluid density & pressure for fine-grained field check.
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let eos = app.get_resource_ref::<EosResource>().unwrap();
    let [ni, nj, nk] = mesh.dims();
    let mut local_rho_sq = 0.0;
    let mut local_p_sq = 0.0;
    let mut local_p_max = 0.0_f64;
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                if !mask.solid[c] {
                    let v = mesh.cell_volume(c);
                    let u = &state.u[c];
                    let p = eos.0.pressure(u);
                    local_rho_sq += u.rho * u.rho * v;
                    local_p_sq += p * p * v;
                    local_p_max = local_p_max.max(p);
                }
            }
        }
    }
    let global_rho_l2 = comm.all_reduce_sum_f64(local_rho_sq).sqrt();
    let global_p_l2 = comm.all_reduce_sum_f64(local_p_sq).sqrt();
    let global_p_max = -comm.all_reduce_min_f64(-local_p_max);

    let err = global_budget.closure_error();
    let scale_m = global_budget.initial_fluid.rho.abs().max(1e-12);
    let scale_e = global_budget.initial_fluid.rho_e.abs().max(1e-12);
    let closure_max = (err.rho.abs() / scale_m).max(err.rho_e.abs() / scale_e);
    let pass = closure_max <= 1e-11 && global_budget.n_covered_total > 0 && global_budget.n_fresh_total > 0;

    if rank == 0 {
        let json = format!(
            "{{\n  \"gate\": \"mpi_rank_invariance\",\n  \"arch\": \"{}\",\n  \"ranks\": {},\n  \"steps\": {},\n  \"sim_time\": {:.15e},\n  \"fluid_rho\": {:.15e},\n  \"fluid_rho_u\": {:.15e},\n  \"fluid_rho_v\": {:.15e},\n  \"fluid_rho_e\": {:.15e},\n  \"nozzle_rho\": {:.15e},\n  \"nozzle_rho_v\": {:.15e},\n  \"nozzle_rho_e\": {:.15e},\n  \"rho_l2\": {:.15e},\n  \"p_l2\": {:.15e},\n  \"p_max\": {:.15e},\n  \"n_covered\": {},\n  \"n_fresh\": {},\n  \"closure_max\": {:.3e},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
            host_arch(),
            size,
            step_done,
            sim_time,
            global_budget.current_fluid.rho,
            global_budget.current_fluid.rho_u,
            global_budget.current_fluid.rho_v,
            global_budget.current_fluid.rho_e,
            global_budget.nozzle_flux.rho,
            global_budget.nozzle_flux.rho_v,
            global_budget.nozzle_flux.rho_e,
            global_rho_l2,
            global_p_l2,
            global_p_max,
            global_budget.n_covered_total,
            global_budget.n_fresh_total,
            closure_max,
            t0_wall.elapsed().as_secs_f64(),
            if pass { "PASS" } else { "FAIL" }
        );
        fs::write(args.out_dir.join(format!("mpi_np{size}.json")), &json).unwrap();
        println!(
            "[mpi np={size}] steps={} t={:.6e} fluid_rho={:.12e} rho_l2={:.12e} p_max={:.6e} closure={:.2e} -> {}",
            step_done,
            sim_time,
            global_budget.current_fluid.rho,
            global_rho_l2,
            global_p_max,
            closure_max,
            if pass { "PASS" } else { "FAIL" }
        );
    }
    pass
}

// ─── Demo: Descending vehicle with downward supersonic jet over flat wall ────

fn run_demo(args: &Args) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    // Ambient atmosphere (low-pressure ambient so the supersonic jet is clearly underexpanded
    // and forms crisp Mach diamonds, a plate shock, and a strong radial wall jet over the ground):
    let p_amb = 10_000.0;
    let t_amb = 250.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    let lx = 4.0_f64;
    let ly = 3.0_f64;
    let nx = args.demo_nx;
    let ny = args.demo_ny;
    let dx = lx / nx as f64;
    let lz = dx;

    let cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall) // flat ground wall at y = 0
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with(BoundarySide::ZLo, SlipWall)
        .with(BoundarySide::ZHi, SlipWall);

    // Descending lander hull: starts at y = 2.15 m, descends at -55 m/s with gentle
    // braking deceleration (+1200 m/s^2) toward hover at y_min = 0.85 m over t_end = 0.032 s.
    // Nozzle exit is at y_body - 0.25, so altitude above ground goes from 1.90 m down to 0.60 m!
    let t_end = 0.032_f64;
    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::RoundedBox2D {
            half_extents: [0.32, 0.25],
            corner_radius: 0.06,
        },
        PrescribedMotion::ConstantAcceleration {
            x0: [0.5 * lx, 2.15, 0.5 * lz],
            v0: [0.0, -55.0, 0.0],
            accel: [0.0, 1100.0, 0.0],
            y_min: Some(0.85),
        },
    );
    // Hot supersonic underexpanded jet: p0 = 320 kPa, T0 = 1600 K, M_e = 2.0
    // => p_e = 40.9 kPa (p_e / p_amb = 4.09), T_e = 889 K, V_e_rel ~ 1195 m/s.
    let noz_spec = NozzleStateSpec::TotalConditions {
        p0: 320_000.0,
        t0: 1600.0,
        mach_exit: 2.0,
    };
    let noz = MovingNozzle::new(0, [0.0, -0.25, 0.0], [0.0, -1.0, 0.0], 0.11, noz_spec);

    let movie_path = args.out_dir.join("descending_jet_demo.cfdmovie");
    // Target ~180 frames over t_end = 0.032 s (6 seconds at 30 fps!).
    let dt_frame = t_end / 180.0;
    let movie_cfg = MovieConfig {
        path: movie_path.clone(),
        fields: vec![
            MovieField::Density,
            MovieField::Pressure,
            MovieField::Mach,
            MovieField::Schlieren,
            MovieField::Solid,
        ],
        cadence: MovieCadence::EveryDt(dt_frame),
        meta: MovieMeta::new("Descending Vehicle with Supersonic Underexpanded Jet over Flat Wall"),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| amb))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], amb)
                .with_nozzles(vec![noz])
                .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated),
        )
        .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new())
        .add_plugins(MovieWriterPlugin::<UniformMesh>::new(movie_cfg));
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    capture_movie_frame::<UniformMesh>(&app);

    let mut traj = fs::File::create(args.out_dir.join("demo_trajectory.csv")).unwrap();
    writeln!(traj, "step,time,body_x,body_y,body_vy,nozzle_y,p_ground_center,p_ground_max").unwrap();

    let mut step;
    let mut t_sim;
    loop {
        run_one_full_step(&mut app, 3);
        let (st, time) = {
            let sstate = app.get_resource_ref::<SolverState>().unwrap();
            (sstate.step, sstate.time)
        };
        step = st;
        t_sim = time;

        if (step % 10 == 0 || t_sim >= t_end)
            && field_efvm_solver::unusable_state(&app).is_none()
        {
            let bodies = app.get_resource_ref::<MovingBodies>().unwrap();
            let p = bodies.0[0].pose;
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let eos = app.get_resource_ref::<EosResource>().unwrap();
            let [ni, _, _] = mesh.dims();
            let p_center = eos.0.pressure(&state.u[mesh.idx(ni / 2, 0, 0)]);
            let mut p_gmax = 0.0_f64;
            for i in 0..ni {
                p_gmax = p_gmax.max(eos.0.pressure(&state.u[mesh.idx(i, 0, 0)]));
            }
            writeln!(
                traj,
                "{step},{t_sim:.8e},{:.6},{:.6},{:.6},{:.6},{p_center:.3},{p_gmax:.3}",
                p.position[0],
                p.position[1],
                p.velocity[1],
                p.position[1] - 0.25
            )
            .unwrap();
        }

        if t_sim >= t_end
            || t0_wall.elapsed().as_secs_f64() > args.max_secs
            || field_efvm_solver::unusable_state(&app).is_some()
        {
            break;
        }
    }

    capture_movie_frame::<UniformMesh>(&app);
    finish_movie(&app, "[demo] ");

    let scan = app.get_resource_ref::<PositivityTripwire>().unwrap().0;
    let tripped = field_efvm_solver::unusable_state(&app).is_some() || scan.tripped();
    let budget = *app.get_resource_ref::<IbmBudget>().unwrap();
    let err = budget.closure_error();
    let closure_max = (err.rho.abs() / budget.initial_fluid.rho.abs().max(1.0))
        .max(err.rho_e.abs() / budget.initial_fluid.rho_e.abs().max(1.0));
    let closure_max = field_efvm_solver::nan_if_unusable(&app, closure_max);
    let pass = !tripped && closure_max <= 1e-11;

    let json = format!(
        "{{\n  \"gate\": \"demo_descending_jet\",\n  \"arch\": \"{}\",\n  \"nx\": {},\n  \"ny\": {},\n  \"steps\": {},\n  \"sim_time\": {:.6e},\n  \"tripped\": {},\n  \"min_rho\": {:.6e},\n  \"min_p\": {:.6e},\n  \"closure_max\": {:.3e},\n  \"n_covered\": {},\n  \"n_fresh\": {},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        nx,
        ny,
        step,
        t_sim,
        tripped,
        scan.min_rho(),
        scan.min_p(),
        closure_max,
        budget.n_covered_total,
        budget.n_fresh_total,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("demo.json"), &json).unwrap();
    println!(
        "[demo] {}x{} steps={} t={:.4}s tripped={} closure={:.2e} cov={} fresh={} wall={:.1}s -> {}",
        nx,
        ny,
        step,
        t_sim,
        tripped,
        closure_max,
        budget.n_covered_total,
        budget.n_fresh_total,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    pass
}

// ─── Gate 6: Axisymmetric (r, z) moving body + supersonic nozzle ─────────────

/// Radius of the gate 6 circular nozzle [m].
const AXISYM_NOZZLE_RADIUS: f64 = 0.14;
/// Radius of the gate 6 sphere [m].
const AXISYM_BODY_RADIUS: f64 = 0.35;
/// Descent speed of the gate 6 sphere [m/s].
const AXISYM_BODY_SPEED: f64 = 60.0;

/// Chamber state and exit Mach number of the gate 6 nozzle.
fn axisym_nozzle_spec() -> NozzleStateSpec {
    NozzleStateSpec::TotalConditions {
        p0: 5.0e5,
        t0: 1500.0,
        mach_exit: 1.5,
    }
}

/// Gate 6 nozzle with the given exit radius [m].
fn axisym_nozzle(radius: f64) -> MovingNozzle {
    MovingNozzle::new(
        0,
        [-AXISYM_BODY_RADIUS, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        radius,
        axisym_nozzle_spec(),
    )
}

fn run_axisym(args: &Args, noz: MovingNozzle) -> bool {
    let t0_wall = Instant::now();
    fs::create_dir_all(&args.out_dir).expect("mkdir out_dir");

    let gas = IdealGas::air();
    let p_amb = 1.0e5;
    let t_amb = 300.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    // Supersonic underexpanded downward nozzle on axis r = 0 (pointing in -z).
    let noz_spec = axisym_nozzle_spec();
    let r_body = AXISYM_BODY_RADIUS;
    let r_noz = AXISYM_NOZZLE_RADIUS;
    let exit_area = std::f64::consts::PI * r_noz * r_noz;
    // Flux through the fixed grid faces, so the exhaust speed includes the body speed.
    let (rho_e, p_e, _t_e, v_rel) = noz_spec.evaluate(&gas);
    let v_world = v_rel + AXISYM_BODY_SPEED;
    let mdot_analytic = rho_e * v_world * exit_area;
    let thrust_analytic = (rho_e * v_world * v_world + p_e) * exit_area;

    let n_steps = args.steps.unwrap_or(200 * args.refine as u64);

    let run_policy = |policy: FreshCellPolicy, label: &str| {
        // Logical x = z (axial, 0..3.0), logical y = r (radial, 0..1.5), nz = 1.
        let cfg = UniformMeshConfig {
            nx: 90 * args.refine,
            ny: 45 * args.refine,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [3.0, 1.5, 0.05],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::XLo, SlipWall) // flat ground wall at z = 0
            .with(BoundarySide::XHi, SupersonicOutflow)
            .with(BoundarySide::YLo, AxisSymmetry) // symmetry axis r = 0
            .with(BoundarySide::YHi, SupersonicOutflow)
            .with_axis(2, SlipWall);

        // Axisymmetric sphere (revolved semicircle of radius r_body) descending in -z.
        let body = MovingRigidBody::new(
            0,
            RigidBodyShape::Cylinder2D { radius: r_body },
            PrescribedMotion::ConstantVelocity {
                x0: [1.8, 0.0, 0.0],
                velocity: [-AXISYM_BODY_SPEED, 0.0, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            },
        );

        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
            .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| amb))
            .add_plugins(IdealGasPlugin)
            .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(StructuredBoundaryPlugin::<AxisymmetricMesh>::new(bcs))
            .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(
                SolverConfig {
                    cfl: 0.35,
                    viscous: false,
                    fixed_dt: None,
                },
            ))
            .add_plugins(
                MovingBodyIbmPlugin::<AxisymmetricMesh>::for_mesh(vec![body], amb)
                    .with_axisymmetric(true)
                    .with_nozzles(vec![noz.clone()])
                    .with_fresh_cell_policy(policy)
                    .with_markers(256),
            )
            .add_plugins(PositivityTripwirePlugin::<AxisymmetricMesh>::new());
        field_efvm_solver::record_unusable_states(&mut app);
        app.prepare();

        // Check revolved sphere surface area 4*pi*R^2.
        let exact_sphere_area = 4.0 * std::f64::consts::PI * r_body * r_body;
        let marker_area: f64 = app
            .get_resource_ref::<field_efvm_ibm::IbmMarkers>()
            .unwrap()
            .markers
            .iter()
            .map(|m| m.area)
            .sum();
        let area_rel_err = (marker_area - exact_sphere_area).abs() / exact_sphere_area;

        let mut exit_area_err = 0.0_f64;
        for _ in 0..n_steps {
            exit_area_err = exit_area_err.max(exit_area_error(&app, exit_area));
            run_one_full_step(&mut app, 3);
            if t0_wall.elapsed().as_secs_f64() > args.max_secs
                || field_efvm_solver::unusable_state(&app).is_some()
            {
                break;
            }
        }

        let (steps_taken, sim_time) = {
            let now = app.get_resource_ref::<SolverState>().unwrap();
            (now.step, now.time)
        };
        let scan = app.get_resource_ref::<PositivityTripwire>().unwrap().0;
        let tripped = field_efvm_solver::unusable_state(&app).is_some() || scan.tripped();
        let budget = *app.get_resource_ref::<IbmBudget>().unwrap();
        let err = budget.closure_error();

        let scale_m = budget.initial_fluid.rho.abs().max(1.0);
        let scale_p = (scale_m * 300.0).max(1.0);
        let scale_e = budget.initial_fluid.rho_e.abs().max(1.0);

        let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
        let rel_rho = measured(err.rho.abs() / scale_m);
        let rel_pz = measured(err.rho_u.abs() / scale_p);
        let rel_pr = measured(err.rho_v.abs() / scale_p);
        let rel_e = measured(err.rho_e.abs() / scale_e);
        let max_closure = rel_rho.max(rel_pz).max(rel_pr).max(rel_e);

        // Max swirl across owned fluid cells.
        let max_swirl = {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mask = reg.expect::<SolidMask>("SolidMask");
            let state = reg.expect::<CfdState>("CfdState");
            let mut ms = 0.0_f64;
            for c in 0..mesh.n_cells_total() {
                if mesh.is_local_cell(c) && !mask.solid[c] {
                    ms = ms.max(state.u[c].rho_w.abs());
                }
            }
            measured(ms)
        };
        let hoop_source_pr = measured(budget.hoop_source.rho_v);

        let mdot_meas = measured(budget.nozzle_flux.rho / sim_time.max(1e-12));
        let thrust_meas = measured((-budget.nozzle_flux.rho_u) / sim_time.max(1e-12));
        let mdot_rel_err = (mdot_meas - mdot_analytic).abs() / mdot_analytic;
        let thrust_rel_err = (thrust_meas - thrust_analytic).abs() / thrust_analytic;

        let pass = !tripped
            && max_closure <= 1e-11
            && area_rel_err <= 0.01
            && max_swirl <= 1e-11
            && mdot_rel_err <= 0.10
            && thrust_rel_err <= 0.15
            && exit_area_err <= 1e-9
            && mdot_rel_err <= IMPOSED_FLUX_TOLERANCE
            && thrust_rel_err <= IMPOSED_FLUX_TOLERANCE
            && hoop_source_pr > 0.0
            && budget.n_covered_total > 0
            && budget.n_fresh_total > 0;

        println!(
            "[axisym:{label}] closure={max_closure:.2e} (rho={rel_rho:.2e} pz={rel_pz:.2e} pr={rel_pr:.2e} E={rel_e:.2e}) area_err={:.3}% mdot={mdot_meas:.3} vs {mdot_analytic:.3} ({:.2}%) thrust={thrust_meas:.1} vs {thrust_analytic:.1} ({:.2}%) hoop={:.3e} swirl={max_swirl:.2e} exit_area_err={exit_area_err:.1e} tripped={} cov={} fresh={} -> {}",
            area_rel_err * 100.0,
            mdot_rel_err * 100.0,
            thrust_rel_err * 100.0,
            hoop_source_pr,
            tripped,
            budget.n_covered_total,
            budget.n_fresh_total,
            if pass { "PASS" } else { "FAIL" }
        );

        (
            pass,
            max_closure,
            rel_rho,
            rel_pz,
            rel_pr,
            rel_e,
            area_rel_err,
            mdot_meas,
            mdot_analytic,
            mdot_rel_err,
            thrust_meas,
            thrust_analytic,
            thrust_rel_err,
            hoop_source_pr,
            max_swirl,
            tripped,
            budget.n_covered_total,
            budget.n_fresh_total,
            exit_area_err,
            steps_taken,
        )
    };

    let r_norm = run_policy(FreshCellPolicy::NormalInterpolated, "normal_interp");
    let r_cons = run_policy(FreshCellPolicy::ConservativeRedistribute, "conservative_redist");
    let pass = r_norm.0 && r_cons.0;

    let json = format!(
        "{{\n  \"gate\": \"axisym_rz\",\n  \"arch\": \"{}\",\n  \"steps\": {},\n  \"normal_interp\": {{\n    \"max_closure_err\": {:.3e},\n    \"rel_err_rho\": {:.3e},\n    \"rel_err_pz\": {:.3e},\n    \"rel_err_pr\": {:.3e},\n    \"rel_err_e\": {:.3e},\n    \"revolved_area_rel_err\": {:.6},\n    \"mdot_meas\": {:.6},\n    \"mdot_analytic\": {:.6},\n    \"mdot_rel_err\": {:.6},\n    \"thrust_meas\": {:.6},\n    \"thrust_analytic\": {:.6},\n    \"thrust_rel_err\": {:.6},\n    \"exit_area_rel_err\": {:.3e},\n    \"hoop_source_pr\": {:.6e},\n    \"max_swirl\": {:.3e},\n    \"tripped\": {},\n    \"n_covered\": {},\n    \"n_fresh\": {},\n    \"pass\": {}\n  }},\n  \"conservative_redist\": {{\n    \"max_closure_err\": {:.3e},\n    \"rel_err_rho\": {:.3e},\n    \"rel_err_pz\": {:.3e},\n    \"rel_err_pr\": {:.3e},\n    \"rel_err_e\": {:.3e},\n    \"revolved_area_rel_err\": {:.6},\n    \"mdot_meas\": {:.6},\n    \"mdot_analytic\": {:.6},\n    \"mdot_rel_err\": {:.6},\n    \"thrust_meas\": {:.6},\n    \"thrust_analytic\": {:.6},\n    \"thrust_rel_err\": {:.6},\n    \"exit_area_rel_err\": {:.3e},\n    \"hoop_source_pr\": {:.6e},\n    \"max_swirl\": {:.3e},\n    \"tripped\": {},\n    \"n_covered\": {},\n    \"n_fresh\": {},\n    \"pass\": {}\n  }},\n  \"wall_secs\": {:.2},\n  \"verdict\": \"{}\"\n}}\n",
        host_arch(),
        r_norm.19.min(r_cons.19),
        r_norm.1, r_norm.2, r_norm.3, r_norm.4, r_norm.5,
        r_norm.6, r_norm.7, r_norm.8, r_norm.9, r_norm.10, r_norm.11, r_norm.12,
        r_norm.18, r_norm.13, r_norm.14, r_norm.15, r_norm.16, r_norm.17, r_norm.0,
        r_cons.1, r_cons.2, r_cons.3, r_cons.4, r_cons.5,
        r_cons.6, r_cons.7, r_cons.8, r_cons.9, r_cons.10, r_cons.11, r_cons.12,
        r_cons.18, r_cons.13, r_cons.14, r_cons.15, r_cons.16, r_cons.17, r_cons.0,
        t0_wall.elapsed().as_secs_f64(),
        if pass { "PASS" } else { "FAIL" }
    );
    fs::write(args.out_dir.join("axisym.json"), &json).unwrap();
    pass
}

fn main() {
    let args = parse_args();
    let ok = match args.mode.as_str() {
        "galilean" => run_galilean(&args),
        "impulsive" => run_impulsive(&args),
        "budget" => run_budget(&args, budget_nozzle(BUDGET_NOZZLE_RADIUS)),
        "positivity" => run_positivity(&args),
        "mpi" => run_mpi(&args),
        "axisym" => run_axisym(&args, axisym_nozzle(AXISYM_NOZZLE_RADIUS)),
        "demo" => run_demo(&args),
        other => {
            eprintln!("Unknown --mode '{other}'. Expected: galilean | impulsive | budget | positivity | mpi | axisym | demo");
            std::process::exit(2);
        }
    };
    if args.mode == "mpi" {
        finalize_mpi();
    }
    if !ok {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Arguments that write to a scratch directory of the named test.
    fn scratch(name: &str) -> Args {
        let dir = format!("moving_ibm_nozzle_{name}_{}", std::process::id());
        Args {
            mode: String::new(),
            out_dir: std::env::temp_dir().join(dir),
            max_secs: f64::INFINITY,
            cells_per_d: 20,
            steps: None,
            refine: 1,
            demo_nx: 0,
            demo_ny: 0,
        }
    }

    /// Check that a gate passes its own nozzle and fails two that blow too little.
    fn check_gate(
        name: &str,
        run: fn(&Args, MovingNozzle) -> bool,
        nozzle: fn(f64) -> MovingNozzle,
        radius: f64,
        short_radius: f64,
    ) {
        let args = scratch(name);
        let full = run(&args, nozzle(radius));
        let staircase = run(&args, nozzle(radius).with_subcell_flux_weighting(false));
        let short = run(&args, nozzle(short_radius));
        fs::remove_dir_all(&args.out_dir).unwrap();
        assert!(full, "{name}: the specified nozzle must pass");
        assert!(!staircase, "{name}: a nozzle of whole cells only must fail");
        assert!(!short, "{name}: a nozzle with 15 % less exit area must fail");
    }

    #[test]
    fn budget_and_axisym_gates_see_missing_nozzle_flow() {
        let r = BUDGET_NOZZLE_RADIUS;
        check_gate("budget", run_budget, budget_nozzle, r, 0.85 * r);
        let r = AXISYM_NOZZLE_RADIUS;
        check_gate("axisym", run_axisym, axisym_nozzle, r, 0.85_f64.sqrt() * r);
    }
}
