//! `bench_noneq_5sp_0d_bath` — Validation harness for `field_efvm_noneq` (benchmarks N01 and N02).
//!
//! Runs individual validation cases by `--case <id>` and writes structured JSON
//! reports (including host/arch provenance, time histories, conservation drifts,
//! equilibrium verification against independent Gibbs minimization and Law of
//! Mass Action, and fixed-step time-step convergence ladders).
//!
//! Supported cases:
//! - `n01_iso_n2_ros2`, `n01_iso_o2_ros2`, `n01_iso_n2_pie`, `n01_iso_n2_sdirk2`
//! - `n01_adiab_n2`, `n01_adiab_o2`, `n01_adiab_air`
//! - `n02_air_4000k`, `n02_air_6000k`, `n02_air_10000k`
//! - `n02_air_6000k_sdirk2`, `n02_air_6000k_soa`

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use field_efvm_noneq::{
    advance_adaptive, elemental_densities, integrate_isothermal_landau_teller,
    invert_t_equilibrium, isothermal_landau_teller_exact, law_of_mass_action_residuals,
    mixture_rho_e_total, solve_adiabatic_equilibrium, step_fixed, vibrational_relaxation_times,
    BathState, EquilibriumModel, IntegratorKind, KineticsConfig, NoneqAir5Config, NoneqAir5Soa,
    ParkHighTCorrection, RelaxationConfig, NUM_SPECIES, P_ATM, SPECIES_NAMES,
};

fn host_and_arch() -> (String, String) {
    let host = env::var("MAC_RUN_HOST")
        .or_else(|_| env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    let arch = format!("{}-{}", env::consts::ARCH, env::consts::OS);
    (host, arch)
}

fn fit_log_order(dts: &[f64], errs: &[f64]) -> f64 {
    let n = dts.len() as f64;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&dt, &err) in dts.iter().zip(errs.iter()) {
        let x = dt.ln();
        let y = err.max(1e-300).ln();
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
    }
    let denom = n * sxx - sx * sx;
    if denom.abs() < 1e-30 {
        0.0
    } else {
        (n * sxy - sx * sy) / denom
    }
}

fn run_n01_isothermal(
    case_id: &str,
    species_idx: usize,
    t_bath: f64,
    tv_0: f64,
    kind: IntegratorKind,
    kind_name: &str,
) -> String {
    let t_start = Instant::now();
    let rel_cfg = RelaxationConfig::default();
    let (_, _, tau_v) =
        isothermal_landau_teller_exact(species_idx, t_bath, P_ATM, tv_0, 0.0, &rel_cfg);
    let t_end = 2.0 * tau_v;
    let (ev_exact, tv_exact, _) =
        isothermal_landau_teller_exact(species_idx, t_bath, P_ATM, tv_0, t_end, &rel_cfg);

    let step_counts = [16usize, 32, 64, 128, 256];
    let mut dts = Vec::new();
    let mut ev_errs = Vec::new();
    let mut tv_errs = Vec::new();

    for &n in &step_counts {
        let (ev_num, tv_num) = integrate_isothermal_landau_teller(
            species_idx,
            t_bath,
            P_ATM,
            tv_0,
            t_end,
            n,
            &rel_cfg,
            kind,
        );
        dts.push(t_end / (n as f64));
        ev_errs.push((ev_num - ev_exact).abs() / ev_exact);
        tv_errs.push((tv_num - tv_exact).abs() / tv_exact);
    }

    // Fit order over finest 4 levels [32, 64, 128, 256]
    let order_ev = fit_log_order(&dts[1..], &ev_errs[1..]);
    let order_tv = fit_log_order(&dts[1..], &tv_errs[1..]);

    // Time history (40 points over [0, 5*tau_v]) for plotting
    let mut hist_t = Vec::new();
    let mut hist_tv_num = Vec::new();
    let mut hist_tv_ex = Vec::new();
    let n_hist = 40usize;
    let t_hist_end = 5.0 * tau_v;
    for k in 0..=n_hist {
        let tk = t_hist_end * (k as f64) / (n_hist as f64);
        let (_, tv_ex, _) =
            isothermal_landau_teller_exact(species_idx, t_bath, P_ATM, tv_0, tk, &rel_cfg);
        let (_, tv_nm) = if k == 0 {
            (0.0, tv_0)
        } else {
            integrate_isothermal_landau_teller(
                species_idx,
                t_bath,
                P_ATM,
                tv_0,
                tk,
                256,
                &rel_cfg,
                kind,
            )
        };
        hist_t.push(tk);
        hist_tv_num.push(tv_nm);
        hist_tv_ex.push(tv_ex);
    }

    let (host, arch) = host_and_arch();
    let wall_s = t_start.elapsed().as_secs_f64();

    let ladder_json: Vec<String> = step_counts
        .iter()
        .enumerate()
        .map(|(i, &n)| {
            format!(
                "    {{\"n_steps\": {}, \"dt\": {:.16e}, \"ev_rel_err\": {:.16e}, \"tv_rel_err\": {:.16e}}}",
                n, dts[i], ev_errs[i], tv_errs[i]
            )
        })
        .collect();

    let hist_json: Vec<String> = (0..=n_hist)
        .map(|k| {
            format!(
                "    {{\"t\": {:.16e}, \"tv_num\": {:.12}, \"tv_exact\": {:.12}}}",
                hist_t[k], hist_tv_num[k], hist_tv_ex[k]
            )
        })
        .collect();

    format!(
        "{{\n\
         \x20 \"case_id\": \"{case_id}\",\n\
         \x20 \"family\": \"n01_isothermal\",\n\
         \x20 \"species\": \"{sp}\",\n\
         \x20 \"integrator\": \"{kind_name}\",\n\
         \x20 \"host\": \"{host}\",\n\
         \x20 \"arch\": \"{arch}\",\n\
         \x20 \"wall_s\": {wall_s:.6},\n\
         \x20 \"t_bath\": {t_bath:.6},\n\
         \x20 \"tv_0\": {tv_0:.6},\n\
         \x20 \"tau_v\": {tau_v:.16e},\n\
         \x20 \"t_end\": {t_end:.16e},\n\
         \x20 \"ev_exact\": {ev_exact:.16e},\n\
         \x20 \"tv_exact\": {tv_exact:.12},\n\
         \x20 \"ev_err_n256\": {ev256:.16e},\n\
         \x20 \"tv_err_n256\": {tv256:.16e},\n\
         \x20 \"order_ev\": {order_ev:.6},\n\
         \x20 \"order_tv\": {order_tv:.6},\n\
         \x20 \"ladder\": [\n{ladder}\n  ],\n\
         \x20 \"history\": [\n{hist}\n  ]\n\
         }}\n",
        sp = SPECIES_NAMES[species_idx],
        ev256 = ev_errs[4],
        tv256 = tv_errs[4],
        ladder = ladder_json.join(",\n"),
        hist = hist_json.join(",\n"),
    )
}

fn run_n01_adiabatic(
    case_id: &str,
    label: &str,
    x_s: [f64; NUM_SPECIES],
    t0: f64,
    tv0: f64,
) -> String {
    let t_start = Instant::now();
    let cfg = NoneqAir5Config {
        relaxation: RelaxationConfig::default(),
        kinetics: KineticsConfig {
            enable_chemistry: false,
            ..KineticsConfig::default()
        },
    };
    let st0 = BathState::from_p_mole_fractions_t_tv(P_ATM, x_s, t0, tv0);
    let t_eq_exact = invert_t_equilibrium(&st0.rho_s, st0.rho_e, 0.5 * (t0 + tv0));

    let taus_0 = vibrational_relaxation_times(&st0.rho_s, t0, &cfg.relaxation);
    let taus_eq = vibrational_relaxation_times(&st0.rho_s, t_eq_exact, &cfg.relaxation);
    let tau_ref = if x_s[0] > 0.0 { taus_0[0] } else { taus_0[1] };
    let tau_eq_slow = if x_s[0] > 0.0 { taus_eq[0] } else { taus_eq[1] };

    // 1. Long-time adiabatic relaxation to thermal equilibrium (t = 40 * tau_v(T_eq))
    let t_long = 40.0 * tau_eq_slow;
    let n_hist = 60usize;
    let mut st = st0;
    let mut max_energy_drift = 0.0_f64;
    let mut max_mass_drift = 0.0_f64;
    let rho0 = st0.density();

    let mut hist_rows = Vec::with_capacity(n_hist + 1);
    hist_rows.push(format!(
        "    {{\"t\": 0.0, \"t_tr\": {:.12}, \"t_v\": {:.12}, \"e_drift\": 0.0}}",
        st.t, st.tv
    ));
    let mut t_cur = 0.0;
    for k in 1..=n_hist {
        // Log-spaced output from 1e-3*tau_ref to 25*tau_ref
        let frac = (k as f64) / (n_hist as f64);
        let t_next = (1e-3 * tau_ref) * (t_long / (1e-3 * tau_ref)).powf(frac);
        let dt_seg = t_next - t_cur;
        advance_adaptive(
            &mut st,
            dt_seg,
            &cfg,
            IntegratorKind::Rosenbrock2,
            1e-8,
            dt_seg * 0.05,
            200_000,
        )
        .expect("n01 adiabatic adaptive failed");
        t_cur = t_next;
        let e_now = mixture_rho_e_total(&st.rho_s, st.t, st.tv);
        let e_drift = (e_now - st0.rho_e).abs() / st0.rho_e.abs().max(1.0);
        let m_drift = (st.density() - rho0).abs() / rho0;
        max_energy_drift = max_energy_drift.max(e_drift);
        max_mass_drift = max_mass_drift.max(m_drift);
        hist_rows.push(format!(
            "    {{\"t\": {:.16e}, \"t_tr\": {:.12}, \"t_v\": {:.12}, \"e_drift\": {:.16e}}}",
            t_cur, st.t, st.tv, e_drift
        ));
    }

    let t_eq_err = (st.t - t_eq_exact).abs() / t_eq_exact;
    let tv_eq_err = (st.tv - t_eq_exact).abs() / t_eq_exact;

    // 2. Fixed-step time-step convergence ladder on [0, 1.5 * tau_ref] vs N=4096 reference
    let t_conv = 1.5 * tau_ref;
    let mut st_ref = st0;
    let dt_ref = t_conv / 4096.0;
    for _ in 0..4096 {
        step_fixed(&mut st_ref, dt_ref, &cfg, IntegratorKind::Rosenbrock2)
            .expect("n01 ref step failed");
    }

    let step_counts = [32usize, 64, 128, 256];
    let mut dts = Vec::new();
    let mut tv_errs = Vec::new();
    let mut t_errs = Vec::new();
    let mut ladder_energy_drift = 0.0_f64;

    for &n in &step_counts {
        let mut s_run = st0;
        let dt = t_conv / (n as f64);
        for _ in 0..n {
            step_fixed(&mut s_run, dt, &cfg, IntegratorKind::Rosenbrock2)
                .expect("n01 ladder step failed");
        }
        let e_now = mixture_rho_e_total(&s_run.rho_s, s_run.t, s_run.tv);
        ladder_energy_drift =
            ladder_energy_drift.max((e_now - st0.rho_e).abs() / st0.rho_e.abs().max(1.0));
        dts.push(dt);
        tv_errs.push((s_run.tv - st_ref.tv).abs() / st_ref.tv);
        t_errs.push((s_run.t - st_ref.t).abs() / st_ref.t);
    }
    max_energy_drift = max_energy_drift.max(ladder_energy_drift);
    let order_tv = fit_log_order(&dts, &tv_errs);
    let order_t = fit_log_order(&dts, &t_errs);

    // Also measure Park high-T correction ratio at 15,000 K for diagnostics
    let st_hi = BathState::from_p_mole_fractions_t_tv(P_ATM, x_s, 15_000.0, 300.0);
    let tau_mw_15k = vibrational_relaxation_times(
        &st_hi.rho_s,
        15_000.0,
        &RelaxationConfig {
            high_t_correction: ParkHighTCorrection::None,
            use_park1993_no_override: true,
        },
    );
    let tau_park_15k =
        vibrational_relaxation_times(&st_hi.rho_s, 15_000.0, &RelaxationConfig::default());
    let sp_idx = if x_s[0] > 0.0 { 0 } else { 1 };
    let park_ratio_15k = tau_park_15k[sp_idx] / tau_mw_15k[sp_idx];

    let (host, arch) = host_and_arch();
    let wall_s = t_start.elapsed().as_secs_f64();

    let ladder_json: Vec<String> = step_counts
        .iter()
        .enumerate()
        .map(|(i, &n)| {
            format!(
                "    {{\"n_steps\": {}, \"dt\": {:.16e}, \"t_rel_err\": {:.16e}, \"tv_rel_err\": {:.16e}}}",
                n, dts[i], t_errs[i], tv_errs[i]
            )
        })
        .collect();

    format!(
        "{{\n\
         \x20 \"case_id\": \"{case_id}\",\n\
         \x20 \"family\": \"n01_adiabatic\",\n\
         \x20 \"mixture\": \"{label}\",\n\
         \x20 \"host\": \"{host}\",\n\
         \x20 \"arch\": \"{arch}\",\n\
         \x20 \"wall_s\": {wall_s:.6},\n\
         \x20 \"t0\": {t0:.6},\n\
         \x20 \"tv0\": {tv0:.6},\n\
         \x20 \"tau_ref\": {tau_ref:.16e},\n\
         \x20 \"t_eq_exact\": {t_eq_exact:.12},\n\
         \x20 \"t_final\": {tf:.12},\n\
         \x20 \"tv_final\": {tvf:.12},\n\
         \x20 \"t_eq_rel_err\": {t_eq_err:.16e},\n\
         \x20 \"tv_eq_rel_err\": {tv_eq_err:.16e},\n\
         \x20 \"max_energy_drift\": {max_energy_drift:.16e},\n\
         \x20 \"max_mass_drift\": {max_mass_drift:.16e},\n\
         \x20 \"order_t\": {order_t:.6},\n\
         \x20 \"order_tv\": {order_tv:.6},\n\
         \x20 \"park_ratio_15000k\": {park_ratio_15k:.6},\n\
         \x20 \"ladder\": [\n{ladder}\n  ],\n\
         \x20 \"history\": [\n{hist}\n  ]\n\
         }}\n",
        tf = st.t,
        tvf = st.tv,
        ladder = ladder_json.join(",\n"),
        hist = hist_rows.join(",\n"),
    )
}

fn run_n02_reacting_air(
    case_id: &str,
    t0: f64,
    tv0: f64,
    t_end: f64,
    t_conv: f64,
    kind: IntegratorKind,
    kind_name: &str,
) -> String {
    let t_start = Instant::now();
    let cfg = NoneqAir5Config::default();
    let x_air = [0.79, 0.21, 0.0, 0.0, 0.0];
    let st0 = BathState::from_p_mole_fractions_t_tv(P_ATM, x_air, t0, tv0);
    let rho0 = st0.density();
    let (n_elem0, o_elem0) = elemental_densities(&st0.rho_s);

    // Independent thermodynamic equilibrium oracle (Helmholtz/Gibbs minimization, zero kinetics)
    let eq = solve_adiabatic_equilibrium(&st0.rho_s, st0.rho_e, t0);

    // 1. Adaptive integration to thermodynamic equilibrium over log-spaced history
    let n_hist = 80usize;
    let t_first = 1.0e-9_f64;
    let mut st = st0;
    let mut max_mass_drift = 0.0_f64;
    let mut max_n_drift = 0.0_f64;
    let mut max_o_drift = 0.0_f64;
    let mut max_energy_drift = 0.0_f64;
    let mut min_rho_s_all = f64::INFINITY;
    let mut total_accepted = 0usize;
    let mut total_rejected = 0usize;

    let mut hist_rows = Vec::with_capacity(n_hist + 1);
    let mut record = |t_val: f64, s: &BathState| {
        let rho = s.density();
        let y: [f64; 5] = [
            s.rho_s[0] / rho,
            s.rho_s[1] / rho,
            s.rho_s[2] / rho,
            s.rho_s[3] / rho,
            s.rho_s[4] / rho,
        ];
        hist_rows.push(format!(
            "    {{\"t\": {:.16e}, \"t_tr\": {:.10}, \"t_v\": {:.10}, \"p\": {:.10e}, \"Y\": [{:.12e}, {:.12e}, {:.12e}, {:.12e}, {:.12e}]}}",
            t_val, s.t, s.tv, s.p, y[0], y[1], y[2], y[3], y[4]
        ));
    };
    record(0.0, &st);

    let mut t_cur = 0.0;
    for k in 1..=n_hist {
        let frac = (k as f64) / (n_hist as f64);
        let t_next = t_first * (t_end / t_first).powf(frac);
        let dt_seg = t_next - t_cur;
        let stats = advance_adaptive(
            &mut st,
            dt_seg,
            &cfg,
            kind,
            1e-7,
            (dt_seg * 0.05).min(1e-9),
            500_000,
        )
        .expect("n02 adaptive failed");
        total_accepted += stats.accepted_steps;
        total_rejected += stats.rejected_steps;
        t_cur = t_next;

        let rho_now = st.density();
        let (n_now, o_now) = elemental_densities(&st.rho_s);
        let e_now = mixture_rho_e_total(&st.rho_s, st.t, st.tv);

        max_mass_drift = max_mass_drift.max((rho_now - rho0).abs() / rho0);
        max_n_drift = max_n_drift.max((n_now - n_elem0).abs() / n_elem0);
        max_o_drift = max_o_drift.max((o_now - o_elem0).abs() / o_elem0);
        max_energy_drift = max_energy_drift.max((e_now - st0.rho_e).abs() / st0.rho_e.abs().max(1.0));
        for &rs in &st.rho_s {
            min_rho_s_all = min_rho_s_all.min(rs);
        }
        record(t_cur, &st);
    }

    let rho_final = st.density();
    let min_rho_s_final = st.rho_s.iter().copied().fold(f64::INFINITY, f64::min);
    let thermal_eq_rel = (st.t - st.tv).abs() / st.t;
    let gibbs_t_rel = (st.t - eq.t_eq).abs() / eq.t_eq;
    let mut gibbs_max_dy = 0.0_f64;
    let mut y_final = [0.0; NUM_SPECIES];
    for (s, y_slot) in y_final.iter_mut().enumerate() {
        *y_slot = st.rho_s[s] / rho_final;
        gibbs_max_dy = gibbs_max_dy.max((*y_slot - eq.mass_fractions[s]).abs());
    }
    let lma = law_of_mass_action_residuals(&st.rho_s, st.t, EquilibriumModel::GibbsFromThermo);
    let max_lma_res = lma.iter().copied().fold(0.0_f64, f64::max);

    // 2. Fixed-step time-step convergence ladder on active reacting transient [t_win0, t_win0 + t_conv]
    // Start from a slightly relaxed state (after t_win0 = 1e-6 s, or 1e-7 s at 10000 K) so all 5
    // species are strictly positive and chemistry + V-T relaxation are strongly coupled.
    let t_win0 = if t0 >= 9000.0 { 1.0e-7 } else { 1.0e-6 };
    let mut st_win0 = st0;
    advance_adaptive(
        &mut st_win0,
        t_win0,
        &cfg,
        IntegratorKind::Rosenbrock2,
        1e-9,
        1e-10,
        200_000,
    )
    .expect("n02 window prep failed");

    let mut st_ref = st_win0;
    let n_ref = 4096usize;
    let dt_ref = t_conv / (n_ref as f64);
    for _ in 0..n_ref {
        step_fixed(&mut st_ref, dt_ref, &cfg, kind).expect("n02 ref step failed");
    }

    let step_counts = [64usize, 128, 256, 512];
    let mut dts = Vec::new();
    let mut t_errs = Vec::new();
    let mut state_l2_errs = Vec::new();
    for &n in &step_counts {
        let mut s_run = st_win0;
        let dt = t_conv / (n as f64);
        for _ in 0..n {
            step_fixed(&mut s_run, dt, &cfg, kind).expect("n02 ladder step failed");
        }
        dts.push(dt);
        t_errs.push((s_run.t - st_ref.t).abs() / st_ref.t);
        let mut sq = 0.0;
        for sp in 0..NUM_SPECIES {
            let d = (s_run.rho_s[sp] - st_ref.rho_s[sp]) / rho0;
            sq += d * d;
        }
        let dtv = (s_run.tv - st_ref.tv) / st_ref.tv;
        sq += dtv * dtv;
        state_l2_errs.push((sq / 6.0).sqrt());
    }
    let order_t = fit_log_order(&dts, &t_errs);
    let order_state = fit_log_order(&dts, &state_l2_errs);

    let (host, arch) = host_and_arch();
    let wall_s = t_start.elapsed().as_secs_f64();

    let ladder_json: Vec<String> = step_counts
        .iter()
        .enumerate()
        .map(|(i, &n)| {
            format!(
                "    {{\"n_steps\": {}, \"dt\": {:.16e}, \"t_rel_err\": {:.16e}, \"state_l2_err\": {:.16e}}}",
                n, dts[i], t_errs[i], state_l2_errs[i]
            )
        })
        .collect();

    format!(
        "{{\n\
         \x20 \"case_id\": \"{case_id}\",\n\
         \x20 \"family\": \"n02_reacting_air\",\n\
         \x20 \"integrator\": \"{kind_name}\",\n\
         \x20 \"host\": \"{host}\",\n\
         \x20 \"arch\": \"{arch}\",\n\
         \x20 \"wall_s\": {wall_s:.6},\n\
         \x20 \"t0\": {t0:.6},\n\
         \x20 \"tv0\": {tv0:.6},\n\
         \x20 \"t_end\": {t_end:.16e},\n\
         \x20 \"accepted_steps\": {total_accepted},\n\
         \x20 \"rejected_steps\": {total_rejected},\n\
         \x20 \"t_final\": {tf:.12},\n\
         \x20 \"tv_final\": {tvf:.12},\n\
         \x20 \"p_final\": {pf:.12e},\n\
         \x20 \"y_final\": [{yf0:.12e}, {yf1:.12e}, {yf2:.12e}, {yf3:.12e}, {yf4:.12e}],\n\
         \x20 \"gibbs_t_eq\": {gteq:.12},\n\
         \x20 \"gibbs_p_eq\": {gpeq:.12e},\n\
         \x20 \"gibbs_y_eq\": [{gy0:.12e}, {gy1:.12e}, {gy2:.12e}, {gy3:.12e}, {gy4:.12e}],\n\
         \x20 \"gibbs_elem_res\": {gelem:.16e},\n\
         \x20 \"gibbs_energy_res\": {gener:.16e},\n\
         \x20 \"max_mass_drift\": {max_mass_drift:.16e},\n\
         \x20 \"max_n_elem_drift\": {max_n_drift:.16e},\n\
         \x20 \"max_o_elem_drift\": {max_o_drift:.16e},\n\
         \x20 \"max_energy_drift\": {max_energy_drift:.16e},\n\
         \x20 \"min_rho_s_all\": {min_rho_s_all:.16e},\n\
         \x20 \"min_rho_s_final\": {min_rho_s_final:.16e},\n\
         \x20 \"thermal_eq_rel\": {thermal_eq_rel:.16e},\n\
         \x20 \"gibbs_t_rel_err\": {gibbs_t_rel:.16e},\n\
         \x20 \"gibbs_max_dy\": {gibbs_max_dy:.16e},\n\
         \x20 \"lma_residuals\": [{l0:.16e}, {l1:.16e}, {l2:.16e}, {l3:.16e}, {l4:.16e}],\n\
         \x20 \"max_lma_res\": {max_lma_res:.16e},\n\
         \x20 \"order_t\": {order_t:.6},\n\
         \x20 \"order_state\": {order_state:.6},\n\
         \x20 \"ladder\": [\n{ladder}\n  ],\n\
         \x20 \"history\": [\n{hist}\n  ]\n\
         }}\n",
        tf = st.t,
        tvf = st.tv,
        pf = st.p,
        yf0 = y_final[0],
        yf1 = y_final[1],
        yf2 = y_final[2],
        yf3 = y_final[3],
        yf4 = y_final[4],
        gteq = eq.t_eq,
        gpeq = eq.p_eq,
        gy0 = eq.mass_fractions[0],
        gy1 = eq.mass_fractions[1],
        gy2 = eq.mass_fractions[2],
        gy3 = eq.mass_fractions[3],
        gy4 = eq.mass_fractions[4],
        gelem = eq.elem_residual,
        gener = eq.energy_residual,
        l0 = lma[0],
        l1 = lma[1],
        l2 = lma[2],
        l3 = lma[3],
        l4 = lma[4],
        ladder = ladder_json.join(",\n"),
        hist = hist_rows.join(",\n"),
    )
}

fn run_n02_soa_crosscheck(case_id: &str) -> String {
    let t_start = Instant::now();
    let cfg = NoneqAir5Config::default();
    let n_cells = 16usize;
    let x_air = [0.79, 0.21, 0.0, 0.0, 0.0];
    let dummy = BathState::from_p_mole_fractions_t_tv(P_ATM, x_air, 6000.0, 300.0);
    let mut soa = NoneqAir5Soa::from_uniform(n_cells, dummy);
    let mut scalars = Vec::with_capacity(n_cells);

    for i in 0..n_cells {
        let t0 = 4000.0 + (i as f64) * 400.0; // 4000..10000 K heterogeneous cells
        let st = BathState::from_p_mole_fractions_t_tv(P_ATM, x_air, t0, 300.0);
        soa.set_cell(i, st);
        scalars.push(st);
    }

    let dt_total = 1.0e-3;
    let soa_steps = soa
        .advance_adaptive_soa(dt_total, &cfg, IntegratorKind::Rosenbrock2, 1e-7, 1e-10, 500_000)
        .expect("SoA adaptive failed");
    for sc in &mut scalars {
        advance_adaptive(sc, dt_total, &cfg, IntegratorKind::Rosenbrock2, 1e-7, 1e-10, 500_000)
            .expect("scalar adaptive failed");
    }

    let mut max_t_diff = 0.0_f64;
    let mut max_tv_diff = 0.0_f64;
    let mut max_rho_diff = 0.0_f64;
    for (i, &sc) in scalars.iter().enumerate() {
        let c = soa.get_cell(i);
        max_t_diff = max_t_diff.max((c.t - sc.t).abs() / sc.t);
        max_tv_diff = max_tv_diff.max((c.tv - sc.tv).abs() / sc.tv);
        let rho = sc.density();
        for s in 0..NUM_SPECIES {
            max_rho_diff = max_rho_diff.max((c.rho_s[s] - sc.rho_s[s]).abs() / rho);
        }
    }

    let (host, arch) = host_and_arch();
    let wall_s = t_start.elapsed().as_secs_f64();

    format!(
        "{{\n\
         \x20 \"case_id\": \"{case_id}\",\n\
         \x20 \"family\": \"n02_soa_crosscheck\",\n\
         \x20 \"host\": \"{host}\",\n\
         \x20 \"arch\": \"{arch}\",\n\
         \x20 \"wall_s\": {wall_s:.6},\n\
         \x20 \"n_cells\": {n_cells},\n\
         \x20 \"total_steps\": {soa_steps},\n\
         \x20 \"max_t_rel_diff\": {max_t_diff:.16e},\n\
         \x20 \"max_tv_rel_diff\": {max_tv_diff:.16e},\n\
         \x20 \"max_rho_rel_diff\": {max_rho_diff:.16e}\n\
         }}\n"
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut case_id: Option<String> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                i += 1;
                case_id = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).map(PathBuf::from);
            }
            _ => {}
        }
        i += 1;
    }

    let case = case_id.unwrap_or_else(|| "n02_air_6000k".to_string());
    let json = match case.as_str() {
        "n01_iso_n2_ros2" => {
            run_n01_isothermal(&case, 0, 5000.0, 300.0, IntegratorKind::Rosenbrock2, "ROS2")
        }
        "n01_iso_o2_ros2" => {
            run_n01_isothermal(&case, 1, 5000.0, 300.0, IntegratorKind::Rosenbrock2, "ROS2")
        }
        "n01_iso_n2_pie" => run_n01_isothermal(
            &case,
            0,
            5000.0,
            300.0,
            IntegratorKind::PointImplicitEuler,
            "PointImplicitEuler",
        ),
        "n01_iso_n2_sdirk2" => {
            run_n01_isothermal(&case, 0, 5000.0, 300.0, IntegratorKind::Sdirk2, "SDIRK2")
        }
        "n01_adiab_n2" => run_n01_adiabatic(&case, "N2", [1.0, 0.0, 0.0, 0.0, 0.0], 5500.0, 300.0),
        "n01_adiab_o2" => run_n01_adiabatic(&case, "O2", [0.0, 1.0, 0.0, 0.0, 0.0], 4000.0, 300.0),
        "n01_adiab_air" => {
            run_n01_adiabatic(&case, "79%N2/21%O2", [0.79, 0.21, 0.0, 0.0, 0.0], 5500.0, 300.0)
        }
        "n02_air_4000k" => run_n02_reacting_air(
            &case,
            4000.0,
            300.0,
            1.0,
            2.0e-5,
            IntegratorKind::Rosenbrock2,
            "ROS2",
        ),
        "n02_air_6000k" => run_n02_reacting_air(
            &case,
            6000.0,
            300.0,
            0.5,
            1.0e-5,
            IntegratorKind::Rosenbrock2,
            "ROS2",
        ),
        "n02_air_10000k" => run_n02_reacting_air(
            &case,
            10000.0,
            300.0,
            0.1,
            2.0e-6,
            IntegratorKind::Rosenbrock2,
            "ROS2",
        ),
        "n02_air_6000k_sdirk2" => run_n02_reacting_air(
            &case,
            6000.0,
            300.0,
            0.5,
            1.0e-5,
            IntegratorKind::Sdirk2,
            "SDIRK2",
        ),
        "n02_air_6000k_soa" => run_n02_soa_crosscheck(&case),
        other => {
            eprintln!("Unknown case: {other}");
            std::process::exit(2);
        }
    };

    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(&path, &json).expect("failed to write output json");
        eprintln!("[bench_noneq_5sp_0d_bath] wrote {}", path.display());
    } else {
        print!("{json}");
    }
}
