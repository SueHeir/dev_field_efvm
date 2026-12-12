use field_efvm_eos::{
    HomogeneousReactionNetwork, IntegrationStatus, MultiSpeciesMixtureEos, Reaction,
    StiffIntegratorConfig, R_UNIVERSAL_NASA,
};

#[test]
fn nasa7_thermodynamic_consistency_and_knot_continuity() {
    let eos = MultiSpeciesMixtureEos::air_carbon_9_species();
    let expected_dhf_kj_mol = [
        ("N2", 0.0),
        ("O2", 0.0),
        ("NO", 91.27),
        ("N", 472.68),
        ("O", 249.18),
        ("CO", -110.53),
        ("CO2", -393.51),
        ("C", 716.68),
        ("C3", 839.95),
    ];

    for (idx, sp) in eos.species().iter().enumerate() {
        // Knot continuity at 1000 K
        let t_lo = 1000.0 - 1e-7;
        let t_hi = 1000.0 + 1e-7;
        assert!(
            (sp.cp_over_r(t_hi) - sp.cp_over_r(t_lo)).abs() < 1e-6,
            "{}: cp/R jump at 1000 K",
            sp.name
        );
        assert!(
            (sp.h_over_rt(t_hi) - sp.h_over_rt(t_lo)).abs() < 1e-6,
            "{}: h/RT jump at 1000 K",
            sp.name
        );
        assert!(
            (sp.s_over_r(t_hi) - sp.s_over_r(t_lo)).abs() < 1e-6,
            "{}: s/R jump at 1000 K",
            sp.name
        );

        // 298.15 K formation enthalpy vs NIST-JANAF
        let (exp_name, exp_dhf) = expected_dhf_kj_mol[idx];
        assert_eq!(sp.name, exp_name);
        let dhf_kj = sp.enthalpy(298.15) * sp.molar_mass * 1e-3;
        assert!(
            (dhf_kj - exp_dhf).abs() < 0.15,
            "{}: dHf(298.15)={dhf_kj:.3} vs expected {exp_dhf:.3} kJ/mol",
            sp.name
        );

        // Derivative consistency across interior and C1 linear extensions
        for &t in &[100.0, 298.15, 700.0, 1500.0, 4000.0, 7500.0] {
            let cp = sp.cp(t);
            let cv = sp.cv(t);
            assert!(cp > sp.r_specific && cv > 0.0, "{}: non-positive cv at {t} K", sp.name);

            let dt = 1e-4 * t;
            let dh_dt = (sp.enthalpy(t + dt) - sp.enthalpy(t - dt)) / (2.0 * dt);
            let de_dt = (sp.internal_energy(t + dt) - sp.internal_energy(t - dt)) / (2.0 * dt);
            let ds_dt = (sp.entropy_std(t + dt) - sp.entropy_std(t - dt)) / (2.0 * dt);
            assert!(
                (dh_dt - cp).abs() <= 1e-6 * cp,
                "{}: dh/dT mismatch at {t} K: {dh_dt} vs {cp}",
                sp.name
            );
            assert!(
                (de_dt - cv).abs() <= 1e-6 * cv,
                "{}: de/dT mismatch at {t} K: {de_dt} vs {cv}",
                sp.name
            );
            assert!(
                (ds_dt - cp / t).abs() <= 1e-6 * (cp / t),
                "{}: ds/dT mismatch at {t} K: {ds_dt} vs {}",
                sp.name,
                cp / t
            );
        }
    }
}

#[test]
fn exact_enthalpy_and_internal_energy_temperature_roundtrip() {
    let eos5 = MultiSpeciesMixtureEos::air_5_species();
    let eos9 = MultiSpeciesMixtureEos::air_carbon_9_species();

    let comps5: [[f64; 5]; 4] = [
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0, 0.0],
        [0.767, 0.233, 0.0, 0.0, 0.0],
        [0.50, 0.10, 0.08, 0.17, 0.15],
    ];
    let temps = [200.0, 298.15, 650.0, 1000.0, 1800.0, 3200.0, 4800.0, 6000.0, 8000.0];
    let guesses = [50.0, 300.0, 10_000.0];

    for y in &comps5 {
        for &t in &temps {
            let e = eos5.internal_energy_mix(y, t);
            let h = eos5.enthalpy_mix(y, t);
            for &g in &guesses {
                let te = eos5.temperature_from_internal_energy(e, y, g);
                let th = eos5.temperature_from_enthalpy(h, y, g);
                assert!(
                    (te - t).abs() / t < 1e-12,
                    "5-sp T(e) round-trip failed at T={t} (guess={g}): got {te}"
                );
                assert!(
                    (th - t).abs() / t < 1e-12,
                    "5-sp T(h) round-trip failed at T={t} (guess={g}): got {th}"
                );
            }
        }
    }

    // 9-species including strongly negative formation enthalpy (pure CO2 and CO/CO2/air mix)
    let comps9: [[f64; 9]; 3] = [
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.0, 0.0],
        [0.45, 0.10, 0.02, 0.03, 0.05, 0.15, 0.12, 0.05, 0.03],
    ];
    for y in &comps9 {
        for &t in &temps {
            let e = eos9.internal_energy_mix(y, t);
            let h = eos9.enthalpy_mix(y, t);
            for &g in &guesses {
                let te = eos9.temperature_from_internal_energy(e, y, g);
                let th = eos9.temperature_from_enthalpy(h, y, g);
                assert!(
                    (te - t).abs() / t < 1e-12,
                    "9-sp T(e) round-trip failed at T={t} (guess={g}): got {te}"
                );
                assert!(
                    (th - t).abs() / t < 1e-12,
                    "9-sp T(h) round-trip failed at T={t} (guess={g}): got {th}"
                );
            }
        }
    }
}

#[test]
fn wilke_mixture_viscosity_and_thermal_conductivity() {
    let eos = MultiSpeciesMixtureEos::air_carbon_9_species();
    let ns = eos.num_species();

    // Pure-species reduction must be exact
    for i in 0..ns {
        let mut y = [0.0; 9];
        y[i] = 1.0;
        for &t in &[300.0, 1500.0, 4500.0] {
            let (mu, k) = eos.wilke_transport(&y, t);
            let mu_ref = eos.species()[i].viscosity(t);
            let k_ref = eos.species()[i].thermal_conductivity(t);
            assert!((mu - mu_ref).abs() <= 1e-14 * mu_ref);
            assert!((k - k_ref).abs() <= 1e-14 * k_ref);
            assert_eq!(mu, eos.wilke_viscosity(&y, t));
            assert_eq!(k, eos.wilke_thermal_conductivity(&y, t));
        }
    }

    // Standard dry air at 300 K
    let y_air = [0.767, 0.233, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let (mu_300, k_300) = eos.wilke_transport(&y_air, 300.0);
    assert!(
        (1.75e-5..=1.95e-5).contains(&mu_300),
        "dry air mu(300 K) out of physical range: {mu_300:.4e}"
    );
    assert!(
        (0.023..=0.029).contains(&k_300),
        "dry air k(300 K) out of physical range: {k_300:.4e}"
    );

    // Monotonicity with temperature for reacting mixture
    let y_mix = [0.40, 0.15, 0.05, 0.05, 0.05, 0.15, 0.10, 0.03, 0.02];
    let mut prev_mu = 0.0;
    let mut prev_k = 0.0;
    for &t in &[300.0, 600.0, 1200.0, 2500.0, 4500.0, 6000.0] {
        let (mu, k) = eos.wilke_transport(&y_mix, t);
        assert!(mu > prev_mu && mu.is_finite());
        assert!(k > prev_k && k.is_finite());
        prev_mu = mu;
        prev_k = k;
    }
}

#[test]
fn positivity_guards_and_sanitization() {
    let eos = MultiSpeciesMixtureEos::air_5_species();
    let bad_y = [-0.2, 0.5, f64::NAN, 0.5, -1e-6];
    let mut clean_y = [0.0; 5];
    eos.sanitize_mass_fractions(&bad_y, &mut clean_y);
    let sum: f64 = clean_y.iter().sum();
    assert!((sum - 1.0).abs() < 1e-15);
    assert!(clean_y.iter().all(|&v| v >= 0.0));
    assert!((clean_y[1] - 0.5).abs() < 1e-15);
    assert!((clean_y[3] - 0.5).abs() < 1e-15);

    // All-zero / invalid mass fractions fall back safely
    let mut fallback = [0.0; 5];
    eos.sanitize_mass_fractions(&[-1.0, 0.0, f64::NAN, -2.0, 0.0], &mut fallback);
    assert_eq!(fallback, [1.0, 0.0, 0.0, 0.0, 0.0]);

    // Guarded temperature & pressure evaluations remain positive and finite
    for &bad_t in &[-500.0, 0.0, f64::NAN] {
        assert_eq!(eos.guard_temperature(bad_t), eos.t_min_guard());
        assert!(eos.cp_mix(&bad_y, bad_t).is_finite());
        assert!(eos.gamma(&bad_y, bad_t) > 1.0);
        assert!(eos.sound_speed(&bad_y, bad_t) > 0.0);
        let (mu, k) = eos.wilke_transport(&bad_y, bad_t);
        assert!(mu > 0.0 && k > 0.0);
    }
    assert_eq!(eos.pressure(-1.0, &clean_y, 300.0), 0.0);
    assert_eq!(
        eos.temperature_from_internal_energy(-1e20, &clean_y, 300.0),
        eos.t_min_guard()
    );
}

#[test]
fn elemental_mass_conservation_rates_jacobian_and_integration() {
    // 5-species air
    let net5 = HomogeneousReactionNetwork::air_5_species_park();
    let rho5_init = [0.55, 0.15, 0.08, 0.12, 0.10];
    let mut omega5 = [0.0; 5];
    let mut jac5 = [0.0; 25];
    net5.production_rates_and_jacobian(&rho5_init, 5000.0, &mut omega5, &mut jac5);

    let max_w5 = omega5.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(max_w5 > 1.0, "expected active 5-sp chemistry at 5000 K");
    let sum_w5: f64 = omega5.iter().sum();
    assert!(sum_w5.abs() < 1e-15 * max_w5, "5-sp mass rate leak: {sum_w5}");

    let mut elem_rate5 = [0.0; 2];
    net5.eos().elemental_densities(&omega5, &mut elem_rate5);
    for (e, &er) in elem_rate5.iter().enumerate() {
        assert!(
            er.abs() < 1e-15 * max_w5,
            "5-sp element {e} rate leak: {er:.3e} (scale {max_w5:.3e})"
        );
    }

    // Check analytic Jacobian vs central finite differences
    for j in 0..5 {
        let dr = 1e-7 * rho5_init[j];
        let mut rp = rho5_init;
        let mut rm = rho5_init;
        rp[j] += dr;
        rm[j] -= dr;
        let mut wp = [0.0; 5];
        let mut wm = [0.0; 5];
        net5.production_rates(&rp, 5000.0, &mut wp);
        net5.production_rates(&rm, 5000.0, &mut wm);
        for i in 0..5 {
            let fd = (wp[i] - wm[i]) / (2.0 * dr);
            let an = jac5[i * 5 + j];
            let scale = an.abs().max(fd.abs()).max(1e-6 * max_w5);
            assert!(
                (an - fd).abs() <= 1e-5 * scale,
                "5-sp Jacobian ({i},{j}) mismatch: analytic={an:.6e} vs fd={fd:.6e}"
            );
        }
    }

    // 9-species air+carbon: rates, Jacobian, isothermal and adiabatic stiff integration
    let net9 = HomogeneousReactionNetwork::air_carbon_9_species();
    let rho9_init = [0.30, 0.12, 0.02, 0.02, 0.04, 0.20, 0.15, 0.08, 0.07];
    let mut omega9 = [0.0; 9];
    let mut jac9 = [0.0; 81];
    net9.production_rates_and_jacobian(&rho9_init, 4000.0, &mut omega9, &mut jac9);

    let max_w9 = omega9.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    assert!(max_w9 > 1.0, "expected active 9-sp chemistry at 4000 K");
    let mut elem_rate9 = [0.0; 3];
    net9.eos().elemental_densities(&omega9, &mut elem_rate9);
    for (e, &er) in elem_rate9.iter().enumerate() {
        assert!(
            er.abs() < 1e-15 * max_w9,
            "9-sp element {e} rate leak: {er:.3e} (scale {max_w9:.3e})"
        );
    }

    let mut elem0 = [0.0; 3];
    net9.eos().elemental_densities(&rho9_init, &mut elem0);
    let rho0: f64 = rho9_init.iter().sum();

    // Isothermal integration
    let mut rho9_iso = rho9_init;
    let cfg = StiffIntegratorConfig::default();
    let stats_iso = net9.advance_isothermal(&mut rho9_iso, 4000.0, 1e-3, &cfg);
    assert!(stats_iso.is_complete(), "{stats_iso:?}");
    assert!(stats_iso.substeps > 0);
    let mut elem_iso = [0.0; 3];
    net9.eos().elemental_densities(&rho9_iso, &mut elem_iso);
    let rho_iso: f64 = rho9_iso.iter().sum();
    assert!(
        (rho_iso - rho0).abs() / rho0 < 1e-15,
        "isothermal total mass drift: {:.3e}",
        (rho_iso - rho0).abs() / rho0
    );
    for e in 0..3 {
        let rel = (elem_iso[e] - elem0[e]).abs() / elem0[e];
        assert!(
            rel < 1e-15,
            "isothermal element {} drift: {rel:.3e}",
            net9.eos().elements()[e].name
        );
    }

    // Adiabatic integration
    let mut rho9_ad = rho9_init;
    let mut t_ad = 4000.0;
    let stats_ad = net9.advance_adiabatic(&mut rho9_ad, &mut t_ad, 1e-3, &cfg);
    assert!(stats_ad.is_complete(), "{stats_ad:?}");
    assert!(stats_ad.substeps > 0);
    let mut elem_ad = [0.0; 3];
    net9.eos().elemental_densities(&rho9_ad, &mut elem_ad);
    let rho_ad: f64 = rho9_ad.iter().sum();
    assert!(
        (rho_ad - rho0).abs() / rho0 < 1e-15,
        "adiabatic total mass drift: {:.3e}",
        (rho_ad - rho0).abs() / rho0
    );
    for e in 0..3 {
        let rel = (elem_ad[e] - elem0[e]).abs() / elem0[e];
        assert!(
            rel < 1e-15,
            "adiabatic element {} drift: {rel:.3e}",
            net9.eos().elements()[e].name
        );
    }
}

#[test]
fn equilibrium_o2_dissociation_curve_2000_to_6000k() {
    let net = HomogeneousReactionNetwork::air_5_species_park();
    let eos = net.eos();
    let m_o2 = eos.species()[1].molar_mass;
    let p_init = 101_325.0;
    let cfg = StiffIntegratorConfig {
        rtol: 1e-8,
        max_substeps: 100_000,
        ..StiffIntegratorConfig::default()
    };

    let temps = [2000.0, 2500.0, 3000.0, 3500.0, 4000.0, 4500.0, 5000.0, 6000.0];
    let mut prev_alpha = -1.0;

    for &t in &temps {
        // Pure O2 at constant volume with initial pressure p_init
        let c0 = p_init / (R_UNIVERSAL_NASA * t);
        let rho0 = c0 * m_o2;
        let mut rho_s = [0.0, rho0, 0.0, 0.0, 0.0];

        // Integrate long enough to reach chemical equilibrium at every temperature
        let dt_eq = if t <= 2500.0 { 10.0 } else { 1.0 };
        let stats = net.advance_isothermal(&mut rho_s, t, dt_eq, &cfg);
        assert!(stats.is_complete(), "T={t}: {stats:?}");

        // Exact analytic constant-volume O2 <-> 2O equilibrium from Gibbs K_c(T):
        // K_c = [O]^2 / [O2] = 4 * alpha^2 * c0 / (1 - alpha)
        let kc = net.equilibrium_constant_kc(1, t);
        let alpha_exact = (-kc + (kc * kc + 16.0 * kc * c0).sqrt()) / (8.0 * c0);
        let alpha_num = rho_s[4] / rho0;

        assert!(
            (alpha_num - alpha_exact).abs() < 1e-6,
            "T={t} K: O2 dissociation alpha={alpha_num:.8} vs exact={alpha_exact:.8}"
        );
        assert!(
            alpha_num > prev_alpha,
            "O2 dissociation curve not monotonic at T={t} K"
        );
        prev_alpha = alpha_num;

        // Exact elemental O conservation < 1e-15
        let mut elem0 = [0.0; 2];
        let mut elem1 = [0.0; 2];
        eos.elemental_densities(&[0.0, rho0, 0.0, 0.0, 0.0], &mut elem0);
        eos.elemental_densities(&rho_s, &mut elem1);
        assert!(
            (elem1[1] - elem0[1]).abs() / elem0[1] < 1e-15,
            "T={t} K: O-atom conservation drift"
        );
    }

    // Physical sanity across the 2000-6000 K sweep
    let kc_2000 = net.equilibrium_constant_kc(1, 2000.0);
    let c0_2000 = p_init / (R_UNIVERSAL_NASA * 2000.0);
    let alpha_2000 = (-kc_2000 + (kc_2000 * kc_2000 + 16.0 * kc_2000 * c0_2000).sqrt()) / (8.0 * c0_2000);
    assert!(alpha_2000 < 0.01, "expected minimal O2 dissociation at 2000 K, got {alpha_2000}");
    assert!(prev_alpha > 0.98, "expected nearly complete O2 dissociation at 6000 K, got {prev_alpha}");
}

#[test]
fn co_oxidation_exothermicity_and_afterburning() {
    let net = HomogeneousReactionNetwork::air_carbon_9_species();
    let eos = net.eos();

    // 1. Standard molar enthalpy of reaction for CO + 0.5 O2 -> CO2 at 298.15 K
    let h_co = eos.species()[5].enthalpy(298.15) * eos.species()[5].molar_mass;
    let h_o2 = eos.species()[1].enthalpy(298.15) * eos.species()[1].molar_mass;
    let h_co2 = eos.species()[6].enthalpy(298.15) * eos.species()[6].molar_mass;
    let dh_rxn_kj = (h_co2 - h_co - 0.5 * h_o2) * 1e-3;
    assert!(
        (dh_rxn_kj - (-282.98)).abs() < 0.1,
        "CO + 0.5 O2 -> CO2 dH_rxn(298.15) = {dh_rxn_kj:.3} kJ/mol"
    );

    // 2. Adiabatic constant-volume CO + 0.5 O2 (+ N2 diluent) afterburning from 1500 K
    let t_init = 1500.0;
    let p_init = 101_325.0;
    let c_tot = p_init / (R_UNIVERSAL_NASA * t_init);
    // Mole fractions: 40% CO, 20% O2, 40% N2
    let mut rho_s = [0.0; 9];
    rho_s[0] = 0.40 * c_tot * eos.species()[0].molar_mass; // N2
    rho_s[1] = 0.20 * c_tot * eos.species()[1].molar_mass; // O2
    rho_s[5] = 0.40 * c_tot * eos.species()[5].molar_mass; // CO
    let rho0: f64 = rho_s.iter().sum();

    let mut y0 = [0.0; 9];
    for i in 0..9 {
        y0[i] = rho_s[i] / rho0;
    }
    let e0 = eos.internal_energy_mix(&y0, t_init);
    let mut elem0 = [0.0; 3];
    eos.elemental_densities(&rho_s, &mut elem0);

    let mut t = t_init;
    let cfg = StiffIntegratorConfig {
        rtol: 1e-7,
        max_substeps: 100_000,
        ..StiffIntegratorConfig::default()
    };
    let stats = net.advance_adiabatic(&mut rho_s, &mut t, 0.1, &cfg);
    assert!(stats.is_complete(), "{stats:?}");
    assert!(stats.substeps > 0);

    // Exothermic heat release: strong temperature rise, CO consumed, CO2 formed
    assert!(
        t > 2800.0,
        "expected strong exothermic temperature rise from CO oxidation, got T={t:.1} K"
    );
    let y_co_final = rho_s[5] / rho0;
    let y_co2_final = rho_s[6] / rho0;
    assert!(
        y_co_final < 0.5 * y0[5],
        "expected substantial CO consumption: Y_CO={y_co_final:.4} vs init {:.4}",
        y0[5]
    );
    assert!(
        y_co2_final > 0.25,
        "expected substantial CO2 formation: Y_CO2={y_co2_final:.4}"
    );

    // Constant-volume internal energy conservation
    let mut y1 = [0.0; 9];
    for i in 0..9 {
        y1[i] = rho_s[i] / rho0;
    }
    let e1 = eos.internal_energy_mix(&y1, t);
    assert!(
        (e1 - e0).abs() / e0.abs().max(1.0) < 1e-11,
        "adiabatic internal energy drift: e1={e1:.6e} vs e0={e0:.6e}"
    );

    // Exact elemental conservation < 1e-15 for N, O, C
    let mut elem1 = [0.0; 3];
    eos.elemental_densities(&rho_s, &mut elem1);
    for e in 0..3 {
        let rel = (elem1[e] - elem0[e]).abs() / elem0[e];
        assert!(
            rel < 1e-15,
            "CO oxidation element {} drift: {rel:.3e}",
            eos.elements()[e].name
        );
    }
}

#[test]
#[should_panic(expected = "violates elemental balance")]
fn reaction_network_rejects_unbalanced_stoichiometry() {
    let eos = MultiSpeciesMixtureEos::air_5_species();
    // Unbalanced: O2 -> O (missing one O atom)
    let bad = Reaction::new("O2 -> O", vec![(1, 1.0)], vec![(4, 1.0)], 1e10, 0.0, 1000.0, true, None);
    let _ = HomogeneousReactionNetwork::new(eos, vec![bad]);
}

#[test]
fn adiabatic_reports_partial_advance() {
    let net = HomogeneousReactionNetwork::air_5_species_park();
    let dt = 1e-3;
    let run = |max_substeps, duration| {
        let mut rho = [0.0, 0.032, 0.0, 0.0, 0.0];
        let mut t = 5000.0;
        let cfg = StiffIntegratorConfig {
            max_substeps,
            ..Default::default()
        };
        let stats = net.advance_adiabatic(&mut rho, &mut t, duration, &cfg);
        (stats, rho)
    };
    let (capped, partial_rho) = run(1, dt);
    let (full, full_rho) = run(100_000, dt);
    assert_eq!(capped.substeps, 1);
    assert!(capped.final_temperature > full.final_temperature + 1000.0);
    assert_eq!(capped.status, IntegrationStatus::MaxSubsteps);
    assert!(!capped.is_complete());
    assert!(capped.advanced_time > 0.0 && capped.advanced_time < dt);
    assert!(full.is_complete());
    assert_eq!(full.advanced_time, dt);
    assert_eq!(run(full.substeps, dt), (full, full_rho));

    let (replay, replay_rho) = run(1, capped.advanced_time);
    assert!(replay.is_complete());
    assert_eq!(replay.final_temperature, capped.final_temperature);
    assert_eq!(replay_rho, partial_rho);
}

#[test]
fn zero_budget_only_completes_zero_duration() {
    let net = HomogeneousReactionNetwork::air_5_species_park();
    let cfg = StiffIntegratorConfig {
        max_substeps: 0,
        ..Default::default()
    };
    for (dt, density, status) in [
        (0.0, 1.0, IntegrationStatus::Complete),
        (1.0, 1.0, IntegrationStatus::MaxSubsteps),
        (f64::NAN, 1.0, IntegrationStatus::InvalidInput),
        (1.0, 0.0, IntegrationStatus::InvalidInput),
    ] {
        let mut rho = [0.0, density, 0.0, 0.0, 0.0];
        let stats = net.advance_isothermal(&mut rho, 5000.0, dt, &cfg);
        assert_eq!(stats.status, status);
        assert_eq!(stats.advanced_time, 0.0);
        assert_eq!(stats.substeps, 0);
    }
}

#[test]
fn isothermal_reports_minimum_step_rejection() {
    let eos = MultiSpeciesMixtureEos::air_5_species();
    let reaction = Reaction::new(
        "O2 + O -> 3O",
        vec![(1, 1.0), (4, 1.0)],
        vec![(4, 3.0)],
        1.0,
        0.0,
        0.0,
        false,
        None,
    );
    let net = HomogeneousReactionNetwork::new(eos, vec![reaction]);
    let initial = [0.0, 0.032, 0.0, 0.0, 0.00016];
    let mut rho = initial;
    let cfg = StiffIntegratorConfig {
        dt_min_ratio: 1.0,
        ..Default::default()
    };
    let stats = net.advance_isothermal(&mut rho, 5000.0, 1.0, &cfg);
    assert_eq!(stats.status, IntegrationStatus::MinStep);
    assert!(!stats.is_complete());
    assert_eq!(stats.advanced_time, 0.0);
    assert_eq!(stats.substeps, 0);
    assert_eq!(stats.rejected_steps, 1);
    assert_eq!(rho, initial);
}
