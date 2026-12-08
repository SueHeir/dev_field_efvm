//! `bench_noneq_5sp_sphere_standoff` — N03 5-species two-temperature air
//! axisymmetric blunt-body sphere shock-standoff validation benchmark.
//!
//! Validates the coupled 2-D axisymmetric 5-species 2-T solver
//! (`field_efvm_noneq::NoneqAxisymSpherePlugin`) against ballistic-range measurements
//! of Nonaka et al. (2000, JTHT 14(2):225–229, Table 1) and Lobb (1964,
//! plotted in Nonaka et al. 2000 Fig. 1) across 3.16–6.0 km/s in air, with:
//! - Frozen/ideal-gas controls on the identical mesh and flux scheme,
//! - Binary-scaling verification (`rho_inf * R = const` at 2x different `R`),
//! - 3-level grid convergence (`32x32`, `64x64`, `128x128`),
//! - Multi-species flux cross-check (`AUSM+-up`, `HLLC`, `Rusanov`),
//! - Strict species positivity & global mass/element/energy conservation,
//! - Real MPI rank invariance (`np = 1, 2, 4` under `--features mpi_uniform`).

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use field_efvm_noneq::grass_mpi::{finalize_mpi, CommResource};
use field_efvm_noneq::{
    freestream_mach, NoneqAir5Config, NoneqAxisymConfig, NoneqAxisymSolver,
    NoneqAxisymSpherePlugin, NoneqConsVar, NoneqFluxKind, NoneqLimiter, NoneqStepMetrics,
    SphereMeshConfig, NUM_SPECIES,
};
use field_core::CommPlugin;
use grass_app::prelude::*;

/// Dry-air freestream mole fractions: 79% N2, 21% O2.
const DRY_AIR_X: [f64; NUM_SPECIES] = [0.79, 0.21, 0.0, 0.0, 0.0];

struct CliArgs {
    case_name: String,
    vel: f64,
    rho_r: f64,
    radius: f64,
    t_inf: f64,
    ni: usize,
    nj: usize,
    flux: NoneqFluxKind,
    limiter: NoneqLimiter,
    cfl: f64,
    frozen: bool,
    max_steps: usize,
    fixed_steps: Option<usize>,
    tol_res: f64,
    min_flow_throughs: f64,
    max_secs: f64,
    out_dir: PathBuf,
}

impl Default for CliArgs {
    fn default() -> Self {
        Self {
            case_name: "nonaka_3490_64".to_string(),
            vel: 3490.0,
            rho_r: 4.0e-4,
            radius: 0.007,
            t_inf: 293.0,
            ni: 64,
            nj: 64,
            flux: NoneqFluxKind::AusmPlusUp,
            limiter: NoneqLimiter::VanLeer,
            cfl: 0.45,
            frozen: false,
            max_steps: 8000,
            fixed_steps: None,
            tol_res: 2.0e-6,
            min_flow_throughs: 8.0,
            max_secs: 300.0,
            out_dir: PathBuf::from("examples/bench_noneq_5sp_sphere_standoff/out"),
        }
    }
}

fn parse_args() -> CliArgs {
    let mut cfg = CliArgs::default();
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                i += 1;
                cfg.case_name = args[i].clone();
            }
            "--vel" => {
                i += 1;
                cfg.vel = args[i].parse().expect("invalid --vel");
            }
            "--rho-r" => {
                i += 1;
                cfg.rho_r = args[i].parse().expect("invalid --rho-r");
            }
            "--radius" => {
                i += 1;
                cfg.radius = args[i].parse().expect("invalid --radius");
            }
            "--t-inf" => {
                i += 1;
                cfg.t_inf = args[i].parse().expect("invalid --t-inf");
            }
            "--ni" => {
                i += 1;
                cfg.ni = args[i].parse().expect("invalid --ni");
            }
            "--nj" => {
                i += 1;
                cfg.nj = args[i].parse().expect("invalid --nj");
            }
            "--flux" => {
                i += 1;
                cfg.flux = NoneqFluxKind::parse(&args[i]).expect("invalid --flux");
            }
            "--limiter" => {
                i += 1;
                cfg.limiter = match args[i].as_str() {
                    "first_order" | "first" => NoneqLimiter::FirstOrder,
                    "minmod" => NoneqLimiter::Minmod,
                    "van_leer" | "vanleer" => NoneqLimiter::VanLeer,
                    other => panic!("unknown --limiter: {other}"),
                };
            }
            "--cfl" => {
                i += 1;
                cfg.cfl = args[i].parse().expect("invalid --cfl");
            }
            "--frozen" => {
                cfg.frozen = true;
            }
            "--max-steps" => {
                i += 1;
                cfg.max_steps = args[i].parse().expect("invalid --max-steps");
            }
            "--fixed-steps" => {
                i += 1;
                cfg.fixed_steps = Some(args[i].parse().expect("invalid --fixed-steps"));
            }
            "--tol-res" => {
                i += 1;
                cfg.tol_res = args[i].parse().expect("invalid --tol-res");
            }
            "--min-flow-throughs" => {
                i += 1;
                cfg.min_flow_throughs = args[i].parse().expect("invalid --min-flow-throughs");
            }
            "--max-secs" => {
                i += 1;
                cfg.max_secs = args[i].parse().expect("invalid --max-secs");
            }
            "--out" => {
                i += 1;
                cfg.out_dir = PathBuf::from(&args[i]);
            }
            other => panic!("unknown CLI argument: {other}"),
        }
        i += 1;
    }
    cfg
}

fn host_label() -> String {
    if let Ok(h) = std::env::var("MAC_RUN_HOST") {
        if !h.is_empty() {
            return h;
        }
    }
    if let Ok(h) = std::env::var("HOSTNAME") {
        if !h.is_empty() {
            return h;
        }
    }
    "local".to_string()
}

fn run_case(args: &CliArgs) {
    let wall_t0 = Instant::now();
    let rho_inf = args.rho_r / args.radius;
    let mach_inf = freestream_mach(args.vel, args.t_inf, DRY_AIR_X);
    let billig_sphere = 0.143 * (3.24 / (mach_inf * mach_inf)).exp();
    let freestream = NoneqConsVar::from_rho_u_t_mole_fractions(rho_inf, args.vel, args.t_inf, DRY_AIR_X);
    let p_inf = freestream.decode(args.t_inf, args.t_inf).p;

    // First initialize CommPlugin in an App to discover rank and n_ranks cleanly.
    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.prepare();
    let (rank, n_ranks) = {
        let comm = app.get_resource_ref::<CommResource>().expect("comm");
        (comm.rank(), comm.size())
    };

    let solver_cfg = NoneqAxisymConfig {
        mesh: SphereMeshConfig::new(args.radius, args.ni, args.nj),
        thermo_kinetics: NoneqAir5Config::default(),
        flux: args.flux,
        limiter: args.limiter,
        cfl: args.cfl,
        enable_sources: !args.frozen,
        freestream,
        t_inf: args.t_inf,
    };

    app.add_plugins(NoneqAxisymSpherePlugin::new(solver_cfg, rank as usize, n_ranks as usize));
    app.prepare();

    let t_ft = args.radius / args.vel;
    let max_steps = args.fixed_steps.unwrap_or(args.max_steps);
    let mut converged = false;
    let mut last_l2 = f64::INFINITY;
    let mut last_linf = f64::INFINITY;
    let mut prev_standoff = 0.0_f64;

    for step in 1..=max_steps {
        app.run();
        let m = *app.get_resource_ref::<NoneqStepMetrics>().expect("metrics");
        last_l2 = m.l2_drho_rel;
        last_linf = m.linf_drho_rel;

        if args.fixed_steps.is_none() && (step % 100 == 0 || step == max_steps) {
            let (ft, standoff, bdry_mass) = {
                let comm = app.get_resource_ref::<CommResource>().expect("comm");
                let solver = app.get_resource_ref::<NoneqAxisymSolver>().expect("solver");
                let d = solver.diagnostics(&comm, last_l2, last_linf);
                (d.sim_time / t_ft, d.delta_over_r_p50, d.bdry_mass_balance)
            };
            let d_standoff = (standoff - prev_standoff).abs() / standoff.max(1e-6);
            prev_standoff = standoff;

            if ft >= args.min_flow_throughs
                && last_l2 <= args.tol_res
                && d_standoff <= 1e-4
                && bdry_mass <= 2e-3
            {
                converged = true;
                break;
            }
            // Check synchronized wall-clock cap across all ranks
            let elapsed = {
                let comm = app.get_resource_ref::<CommResource>().expect("comm");
                -comm.all_reduce_min_f64(-wall_t0.elapsed().as_secs_f64())
            };
            if elapsed >= args.max_secs {
                break;
            }
        }
    }

    let wall_s = wall_t0.elapsed().as_secs_f64();
    let comm = app.get_resource_ref::<CommResource>().expect("comm");
    let solver = app.get_resource_ref::<NoneqAxisymSolver>().expect("solver");
    let diag = solver.diagnostics(&comm, last_l2, last_linf);
    let profile = solver.stagnation_profile();

    if rank == 0 {
        fs::create_dir_all(&args.out_dir).expect("create --out dir");
        let flow_throughs = diag.sim_time / t_ft;
        let host = host_label();
        let arch = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);

        let json_path = args.out_dir.join(format!("{}.json", args.case_name));
        let json = format!(
            "{{\n\
             \"case\": \"{}\",\n\
             \"host\": \"{}\",\n\
             \"arch\": \"{}\",\n\
             \"n_ranks\": {},\n\
             \"wall_s\": {:.6},\n\
             \"vel_m_s\": {:.6},\n\
             \"rho_r_kg_m2\": {:.8e},\n\
             \"radius_m\": {:.8},\n\
             \"rho_inf_kg_m3\": {:.8e},\n\
             \"p_inf_pa\": {:.6},\n\
             \"t_inf_k\": {:.4},\n\
             \"mach_inf\": {:.6},\n\
             \"billig_sphere_delta_r\": {:.6},\n\
             \"ni\": {},\n\
             \"nj\": {},\n\
             \"flux\": \"{}\",\n\
             \"limiter\": \"{}\",\n\
             \"cfl\": {:.4},\n\
             \"frozen\": {},\n\
             \"steps\": {},\n\
             \"converged\": {},\n\
             \"sim_time_s\": {:.8e},\n\
             \"flow_throughs\": {:.4},\n\
             \"dt_final_s\": {:.8e},\n\
             \"l2_drho_rel\": {:.8e},\n\
             \"linf_drho_rel\": {:.8e},\n\
             \"delta_over_r_p50\": {:.12},\n\
             \"delta_over_r_grad_rho\": {:.12},\n\
             \"t_stag_k\": {:.8},\n\
             \"tv_stag_k\": {:.8},\n\
             \"t_peak_k\": {:.8},\n\
             \"p_stag_pa\": {:.6},\n\
             \"y_stag_n2\": {:.12},\n\
             \"y_stag_o2\": {:.12},\n\
             \"y_stag_no\": {:.12},\n\
             \"y_stag_n\": {:.12},\n\
             \"y_stag_o\": {:.12},\n\
             \"min_rho_s\": {:.8e},\n\
             \"min_rho\": {:.8e},\n\
             \"min_t\": {:.6},\n\
             \"min_tv\": {:.6},\n\
             \"min_p\": {:.6},\n\
             \"any_nonfinite\": {},\n\
             \"max_src_mass_drift\": {:.8e},\n\
             \"max_src_elem_n_drift\": {:.8e},\n\
             \"max_src_elem_o_drift\": {:.8e},\n\
             \"max_src_energy_drift\": {:.8e},\n\
             \"bdry_mass_balance\": {:.8e},\n\
             \"bdry_elem_n_balance\": {:.8e},\n\
             \"bdry_elem_o_balance\": {:.8e},\n\
             \"bdry_energy_balance\": {:.8e},\n\
             \"global_rho_l2\": {:.15e},\n\
             \"fallback_count\": {}\n\
             }}\n",
            args.case_name,
            host,
            arch,
            n_ranks,
            wall_s,
            args.vel,
            args.rho_r,
            args.radius,
            rho_inf,
            p_inf,
            args.t_inf,
            mach_inf,
            billig_sphere,
            args.ni,
            args.nj,
            args.flux.name(),
            args.limiter.name(),
            args.cfl,
            args.frozen,
            diag.step,
            converged,
            diag.sim_time,
            flow_throughs,
            diag.dt,
            diag.l2_drho_rel,
            diag.linf_drho_rel,
            diag.delta_over_r_p50,
            diag.delta_over_r_grad_rho,
            diag.t_stag,
            diag.tv_stag,
            diag.t_peak,
            diag.p_stag,
            diag.y_stag[0],
            diag.y_stag[1],
            diag.y_stag[2],
            diag.y_stag[3],
            diag.y_stag[4],
            diag.min_rho_s,
            diag.min_rho,
            diag.min_t,
            diag.min_tv,
            diag.min_p,
            diag.any_nonfinite,
            diag.max_src_mass_drift,
            diag.max_src_elem_n_drift,
            diag.max_src_elem_o_drift,
            diag.max_src_energy_drift,
            diag.bdry_mass_balance,
            diag.bdry_elem_n_balance,
            diag.bdry_elem_o_balance,
            diag.bdry_energy_balance,
            diag.global_rho_l2,
            diag.fallback_count,
        );
        fs::write(&json_path, json).expect("write JSON");

        // Write stagnation-line profile CSV
        let csv_path = args.out_dir.join(format!("{}_profile.csv", args.case_name));
        let mut f = fs::File::create(&csv_path).expect("create profile CSV");
        writeln!(f, "s_over_r,rho,p,t,tv,u,y_n2,y_o2,y_no,y_n,y_o").unwrap();
        for s in &profile {
            writeln!(
                f,
                "{:.8e},{:.8e},{:.8e},{:.6},{:.6},{:.6},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e}",
                s.s_over_r, s.rho, s.p, s.t, s.tv, s.u,
                s.y_s[0], s.y_s[1], s.y_s[2], s.y_s[3], s.y_s[4]
            )
            .unwrap();
        }

        println!(
            "[{}] host={} np={} grid={}x{} flux={} frozen={} V={:.0}m/s rhoR={:.1e} | \
             steps={} ft={:.2} l2={:.2e} | d/R(p50)={:.5} d/R(grad)={:.5} | \
             Tstag={:.0}K Tvstag={:.0}K Tpeak={:.0}K YO={:.4} | bdry_m={:.2e} wall={:.2}s",
            args.case_name,
            host,
            n_ranks,
            args.ni,
            args.nj,
            args.flux.name(),
            args.frozen,
            args.vel,
            args.rho_r,
            diag.step,
            flow_throughs,
            diag.l2_drho_rel,
            diag.delta_over_r_p50,
            diag.delta_over_r_grad_rho,
            diag.t_stag,
            diag.tv_stag,
            diag.t_peak,
            diag.y_stag[4],
            diag.bdry_mass_balance,
            wall_s
        );
    }
}

fn main() {
    let args = parse_args();
    run_case(&args);
    finalize_mpi();
}
