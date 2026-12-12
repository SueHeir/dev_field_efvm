//! Generic homogeneous finite-rate gas kinetics with Gibbs equilibrium and stiff integration.

use crate::multispecies::{MultiSpeciesMixtureEos, MAX_ELEMENTS, P_REF_NASA7};
use crate::thermally_perfect::R_UNIVERSAL_NASA;

/// Stack-allocated linear-solver capacity (covers 5-species and 9-species presets allocation-free).
const MAX_STACK_SPECIES: usize = 16;

/// Elementary modified-Arrhenius reaction in SI units (`m`, `mol`, `s`, `K`).
#[derive(Debug, Clone, PartialEq)]
pub struct Reaction {
    /// Human-readable reaction equation (e.g., `"O2 + M <-> 2O + M"`).
    pub name: String,
    /// Reactant stoichiometric pairs `(species_idx, nu_react)`.
    pub reactants: Vec<(usize, f64)>,
    /// Product stoichiometric pairs `(species_idx, nu_prod)`.
    pub products: Vec<(usize, f64)>,
    /// Pre-exponential factor `A` in SI units (`[m^3/mol]^(order - 1) / s`).
    pub a_si: f64,
    /// Temperature exponent `beta` in `k_f(T) = A * T^beta * exp(-theta_a / T)`.
    pub beta: f64,
    /// Activation temperature `theta_a = E_a / R_u` (K).
    pub theta_a: f64,
    /// If `true`, backward rate `k_b = k_f / K_c(T)` is computed from Gibbs equilibrium.
    pub reversible: bool,
    /// Optional third-body collision efficiencies `alpha_{r,s}` of length `num_species`.
    pub third_body_eff: Option<Vec<f64>>,
    net_stoich: Vec<(usize, f64)>,
    delta_nu: f64,
}

impl Reaction {
    /// Construct an elementary reaction and precompute its net stoichiometry.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        name: impl Into<String>,
        reactants: Vec<(usize, f64)>,
        products: Vec<(usize, f64)>,
        a_si: f64,
        beta: f64,
        theta_a: f64,
        reversible: bool,
        third_body_eff: Option<Vec<f64>>,
    ) -> Self {
        assert!(a_si.is_finite() && a_si >= 0.0, "Reaction: a_si must be finite and >= 0");
        assert!(beta.is_finite(), "Reaction: beta must be finite");
        assert!(theta_a.is_finite(), "Reaction: theta_a must be finite");
        for &(_, nu) in reactants.iter().chain(products.iter()) {
            assert!(nu.is_finite() && nu > 0.0, "Reaction: stoichiometric coeff must be > 0");
        }
        let mut net_stoich: Vec<(usize, f64)> = Vec::new();
        for &(s, nu) in &reactants {
            if let Some(entry) = net_stoich.iter_mut().find(|(idx, _)| *idx == s) {
                entry.1 -= nu;
            } else {
                net_stoich.push((s, -nu));
            }
        }
        for &(s, nu) in &products {
            if let Some(entry) = net_stoich.iter_mut().find(|(idx, _)| *idx == s) {
                entry.1 += nu;
            } else {
                net_stoich.push((s, nu));
            }
        }
        net_stoich.retain(|&(_, dnu)| dnu.abs() > 0.0);
        let delta_nu: f64 = net_stoich.iter().map(|&(_, dnu)| dnu).sum();
        Self {
            name: name.into(),
            reactants,
            products,
            a_si,
            beta,
            theta_a,
            reversible,
            third_body_eff,
            net_stoich,
            delta_nu,
        }
    }

    /// Net stoichiometric change `sum_s (nu''_s - nu'_s)`.
    #[inline]
    pub fn delta_nu(&self) -> f64 {
        self.delta_nu
    }
}

/// Configuration for the point-implicit subcycled stiff integrator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StiffIntegratorConfig {
    /// Maximum number of accepted substeps before returning early.
    pub max_substeps: usize,
    /// Relative tolerance for step-doubling adaptive step control.
    pub rtol: f64,
    /// Minimum substep ratio `dt_min / dt_total`.
    pub dt_min_ratio: f64,
    /// Positive temperature guard (K).
    pub t_min_guard: f64,
}

impl Default for StiffIntegratorConfig {
    fn default() -> Self {
        Self {
            max_substeps: 50_000,
            rtol: 1e-6,
            dt_min_ratio: 1e-14,
            t_min_guard: 50.0,
        }
    }
}

/// Reason the stiff integrator stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegrationStatus {
    /// The requested interval was covered, including a zero-duration request.
    Complete,
    /// The accepted substep budget ran out before the interval ended.
    MaxSubsteps,
    /// Halving a failed step would fall below the minimum step size.
    MinStep,
    /// The duration or total density was invalid.
    InvalidInput,
}

/// The in-place state includes all accepted substeps, even on incomplete advances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntegrationStats {
    /// Time covered by accepted substeps (s).
    pub advanced_time: f64,
    /// Reason integration stopped.
    pub status: IntegrationStatus,
    /// Number of accepted substeps.
    pub substeps: usize,
    /// Number of rejected substeps (step halvings).
    pub rejected_steps: usize,
    /// Final gas temperature (K).
    pub final_temperature: f64,
}

impl IntegrationStats {
    /// Whether the entire requested interval was covered.
    pub fn is_complete(&self) -> bool {
        self.status == IntegrationStatus::Complete
    }
}

/// Generic homogeneous finite-rate gas-phase reaction network.
#[derive(Debug, Clone)]
pub struct HomogeneousReactionNetwork {
    eos: MultiSpeciesMixtureEos,
    reactions: Vec<Reaction>,
}

impl HomogeneousReactionNetwork {
    /// Construct a reaction network and verify exact elemental conservation for every reaction.
    ///
    /// # Panics
    /// Panics if any reaction references an out-of-range species, has a mismatched third-body
    /// vector length, or violates elemental atom balance.
    pub fn new(eos: MultiSpeciesMixtureEos, reactions: Vec<Reaction>) -> Self {
        let ns = eos.num_species();
        let ne = eos.num_elements();
        for rxn in &reactions {
            for &(s, _) in rxn.reactants.iter().chain(rxn.products.iter()) {
                assert!(
                    s < ns,
                    "Reaction '{}': species index {s} out of range (num_species={ns})",
                    rxn.name
                );
            }
            if let Some(ref eff) = rxn.third_body_eff {
                assert_eq!(
                    eff.len(),
                    ns,
                    "Reaction '{}': third_body_eff length {} != num_species {ns}",
                    rxn.name,
                    eff.len()
                );
            }
            for e in 0..ne {
                let balance: f64 = rxn
                    .net_stoich
                    .iter()
                    .map(|&(s, dnu)| dnu * eos.species()[s].elem_counts[e])
                    .sum();
                assert!(
                    balance.abs() <= 1e-12,
                    "Reaction '{}' violates elemental balance for '{}' (residual={balance})",
                    rxn.name,
                    eos.elements()[e].name
                );
            }
        }
        Self { eos, reactions }
    }

    /// Built-in 5-species air preset (`N2, O2, NO, N, O` — Park 1993, JTHT 7(3):385–398, Table 1).
    pub fn air_5_species_park() -> Self {
        let eos = MultiSpeciesMixtureEos::air_5_species();
        // Indices: 0: N2, 1: O2, 2: NO, 3: N, 4: O
        let reactions = vec![
            Reaction::new(
                "N2 + M <-> 2N + M",
                vec![(0, 1.0)],
                vec![(3, 2.0)],
                7.0e15,
                -1.6,
                113_200.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 30.0 / 7.0, 30.0 / 7.0]),
            ),
            Reaction::new(
                "O2 + M <-> 2O + M",
                vec![(1, 1.0)],
                vec![(4, 2.0)],
                2.0e15,
                -1.5,
                59_500.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 5.0, 5.0]),
            ),
            Reaction::new(
                "NO + M <-> N + O + M",
                vec![(2, 1.0)],
                vec![(3, 1.0), (4, 1.0)],
                5.0e9,
                0.0,
                75_500.0,
                true,
                Some(vec![1.0, 1.0, 22.0, 22.0, 22.0]),
            ),
            Reaction::new(
                "N2 + O <-> NO + N",
                vec![(0, 1.0), (4, 1.0)],
                vec![(2, 1.0), (3, 1.0)],
                6.4e11,
                -1.0,
                38_400.0,
                true,
                None,
            ),
            Reaction::new(
                "NO + O <-> O2 + N",
                vec![(2, 1.0), (4, 1.0)],
                vec![(1, 1.0), (3, 1.0)],
                8.4e6,
                0.0,
                19_450.0,
                true,
                None,
            ),
        ];
        Self::new(eos, reactions)
    }

    /// Built-in 9-species air+carbon preset (`N2, O2, NO, N, O, CO, CO2, C, C3`), combining
    /// Park (1993) air dissociation with Park et al. (1994) CO2/CO/C/C3 reactions.
    pub fn air_carbon_9_species() -> Self {
        let eos = MultiSpeciesMixtureEos::air_carbon_9_species();
        // Indices: 0: N2, 1: O2, 2: NO, 3: N, 4: O, 5: CO, 6: CO2, 7: C, 8: C3
        let reactions = vec![
            Reaction::new(
                "N2 + M <-> 2N + M",
                vec![(0, 1.0)],
                vec![(3, 2.0)],
                7.0e15,
                -1.6,
                113_200.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 30.0 / 7.0, 30.0 / 7.0, 1.0, 1.0, 30.0 / 7.0, 1.0]),
            ),
            Reaction::new(
                "O2 + M <-> 2O + M",
                vec![(1, 1.0)],
                vec![(4, 2.0)],
                2.0e15,
                -1.5,
                59_500.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 5.0, 5.0, 1.0, 1.0, 5.0, 1.0]),
            ),
            Reaction::new(
                "NO + M <-> N + O + M",
                vec![(2, 1.0)],
                vec![(3, 1.0), (4, 1.0)],
                5.0e9,
                0.0,
                75_500.0,
                true,
                Some(vec![1.0, 1.0, 22.0, 22.0, 22.0, 1.0, 1.0, 22.0, 1.0]),
            ),
            Reaction::new(
                "N2 + O <-> NO + N",
                vec![(0, 1.0), (4, 1.0)],
                vec![(2, 1.0), (3, 1.0)],
                6.4e11,
                -1.0,
                38_400.0,
                true,
                None,
            ),
            Reaction::new(
                "NO + O <-> O2 + N",
                vec![(2, 1.0), (4, 1.0)],
                vec![(1, 1.0), (3, 1.0)],
                8.4e6,
                0.0,
                19_450.0,
                true,
                None,
            ),
            // Park et al. (1994), JTHT 8(1):9-23, Table 1: CO2/CO/C reactions
            Reaction::new(
                "CO2 + M <-> CO + O + M",
                vec![(6, 1.0)],
                vec![(5, 1.0), (4, 1.0)],
                6.9e15,
                -1.5,
                63_275.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 14.0 / 6.9, 14.0 / 6.9, 1.0, 1.0, 14.0 / 6.9, 1.0]),
            ),
            Reaction::new(
                "CO2 + O <-> CO + O2",
                vec![(6, 1.0), (4, 1.0)],
                vec![(5, 1.0), (1, 1.0)],
                2.1e7,
                0.0,
                27_800.0,
                true,
                None,
            ),
            Reaction::new(
                "CO + M <-> C + O + M",
                vec![(5, 1.0)],
                vec![(7, 1.0), (4, 1.0)],
                2.3e14,
                -1.0,
                129_000.0,
                true,
                Some(vec![1.0, 1.0, 1.0, 34.0 / 23.0, 34.0 / 23.0, 1.0, 1.0, 34.0 / 23.0, 1.0]),
            ),
            Reaction::new(
                "CO + O <-> C + O2",
                vec![(5, 1.0), (4, 1.0)],
                vec![(7, 1.0), (1, 1.0)],
                3.9e7,
                -0.18,
                69_200.0,
                true,
                None,
            ),
            Reaction::new(
                "C3 + M <-> 3C + M",
                vec![(8, 1.0)],
                vec![(7, 3.0)],
                8.4e14,
                -1.5,
                87_740.0,
                true,
                Some(vec![1.0; 9]),
            ),
        ];
        Self::new(eos, reactions)
    }

    /// Underlying multi-species thermodynamics and transport EOS.
    #[inline]
    pub fn eos(&self) -> &MultiSpeciesMixtureEos {
        &self.eos
    }

    /// Slice of elementary reactions.
    #[inline]
    pub fn reactions(&self) -> &[Reaction] {
        &self.reactions
    }

    /// Forward modified-Arrhenius rate coefficient `k_f,r(T)` in SI units.
    #[inline]
    pub fn forward_rate_coeff(&self, rxn_idx: usize, t: f64) -> f64 {
        let rxn = &self.reactions[rxn_idx];
        let tg = self.eos.guard_temperature(t);
        if rxn.a_si == 0.0 {
            return 0.0;
        }
        let log_kf = rxn.a_si.ln() + rxn.beta * tg.ln() - rxn.theta_a / tg;
        log_kf.clamp(-700.0, 700.0).exp()
    }

    /// Concentration-based Gibbs equilibrium constant `K_c,r(T)` in `[mol/m^3]^{Delta nu_r}`.
    #[inline]
    pub fn equilibrium_constant_kc(&self, rxn_idx: usize, t: f64) -> f64 {
        let rxn = &self.reactions[rxn_idx];
        let tg = self.eos.guard_temperature(t);
        let mut dg_over_rt = 0.0;
        for &(s, dnu) in &rxn.net_stoich {
            dg_over_rt += dnu * self.eos.species()[s].g_over_rt(tg);
        }
        let ln_kc = -dg_over_rt + rxn.delta_nu * (P_REF_NASA7 / (R_UNIVERSAL_NASA * tg)).ln();
        ln_kc.clamp(-650.0, 650.0).exp()
    }

    /// Backward rate coefficient `k_b,r(T) = k_f,r(T) / K_c,r(T)` in SI units.
    #[inline]
    pub fn backward_rate_coeff(&self, rxn_idx: usize, t: f64) -> f64 {
        if !self.reactions[rxn_idx].reversible {
            return 0.0;
        }
        let kf = self.forward_rate_coeff(rxn_idx, t);
        if kf == 0.0 {
            return 0.0;
        }
        let kc = self.equilibrium_constant_kc(rxn_idx, t);
        kf / kc
    }

    /// Evaluate species mass production rates `omega_dot_s` [kg/(m³·s)] without heap allocation.
    pub fn production_rates(&self, rho_s: &[f64], t: f64, omega_out: &mut [f64]) {
        let ns = self.eos.num_species();
        debug_assert_eq!(rho_s.len(), ns);
        debug_assert_eq!(omega_out.len(), ns);
        for v in omega_out.iter_mut().take(ns) {
            *v = 0.0;
        }
        let tg = self.eos.guard_temperature(t);
        let species = self.eos.species();

        for (r_idx, rxn) in self.reactions.iter().enumerate() {
            let kf = self.forward_rate_coeff(r_idx, tg);
            let kb = if rxn.reversible && kf > 0.0 {
                kf / self.equilibrium_constant_kc(r_idx, tg)
            } else {
                0.0
            };
            let m_factor = match rxn.third_body_eff {
                Some(ref eff) => {
                    let mut m = 0.0;
                    for s in 0..ns {
                        let rs = rho_s[s];
                        if rs > 0.0 {
                            m += eff[s] * rs * species[s].inv_molar_mass;
                        }
                    }
                    m
                }
                None => 1.0,
            };
            let prod_f = conc_product(&rxn.reactants, rho_s, species);
            let prod_b = if rxn.reversible {
                conc_product(&rxn.products, rho_s, species)
            } else {
                0.0
            };
            let q_r = m_factor * (kf * prod_f - kb * prod_b);
            for &(s, dnu) in &rxn.net_stoich {
                omega_out[s] += species[s].molar_mass * dnu * q_r;
            }
        }
    }

    /// Evaluate production rates `omega_out` and isothermal analytic Jacobian `jac_out`
    /// (`d(omega_i)/d(rho_j)`, row-major `ns * ns`) without heap allocation.
    pub fn production_rates_and_jacobian(
        &self,
        rho_s: &[f64],
        t: f64,
        omega_out: &mut [f64],
        jac_out: &mut [f64],
    ) {
        let ns = self.eos.num_species();
        debug_assert_eq!(rho_s.len(), ns);
        debug_assert_eq!(omega_out.len(), ns);
        debug_assert_eq!(jac_out.len(), ns * ns);
        for v in omega_out.iter_mut().take(ns) {
            *v = 0.0;
        }
        for v in jac_out.iter_mut().take(ns * ns) {
            *v = 0.0;
        }
        let tg = self.eos.guard_temperature(t);
        let species = self.eos.species();

        for (r_idx, rxn) in self.reactions.iter().enumerate() {
            let kf = self.forward_rate_coeff(r_idx, tg);
            let kb = if rxn.reversible && kf > 0.0 {
                kf / self.equilibrium_constant_kc(r_idx, tg)
            } else {
                0.0
            };
            let m_factor = match rxn.third_body_eff {
                Some(ref eff) => {
                    let mut m = 0.0;
                    for s in 0..ns {
                        let rs = rho_s[s];
                        if rs > 0.0 {
                            m += eff[s] * rs * species[s].inv_molar_mass;
                        }
                    }
                    m
                }
                None => 1.0,
            };
            let prod_f = conc_product(&rxn.reactants, rho_s, species);
            let prod_b = if rxn.reversible {
                conc_product(&rxn.products, rho_s, species)
            } else {
                0.0
            };
            let rate_diff = kf * prod_f - kb * prod_b;
            let q_r = m_factor * rate_diff;
            for &(i, dnu_i) in &rxn.net_stoich {
                omega_out[i] += species[i].molar_mass * dnu_i * q_r;
            }

            if let Some(ref eff) = rxn.third_body_eff {
                for j in 0..ns {
                    let dq_drhoj = eff[j] * species[j].inv_molar_mass * rate_diff;
                    if dq_drhoj != 0.0 {
                        for &(i, dnu_i) in &rxn.net_stoich {
                            jac_out[i * ns + j] += species[i].molar_mass * dnu_i * dq_drhoj;
                        }
                    }
                }
            }
            for (pos, &(j, nu_j)) in rxn.reactants.iter().enumerate() {
                let dpf_dcj = conc_product_deriv(&rxn.reactants, pos, nu_j, rho_s, species);
                let dq_drhoj = m_factor * kf * dpf_dcj * species[j].inv_molar_mass;
                if dq_drhoj != 0.0 {
                    for &(i, dnu_i) in &rxn.net_stoich {
                        jac_out[i * ns + j] += species[i].molar_mass * dnu_i * dq_drhoj;
                    }
                }
            }
            if rxn.reversible {
                for (pos, &(j, nu_j)) in rxn.products.iter().enumerate() {
                    let dpb_dcj = conc_product_deriv(&rxn.products, pos, nu_j, rho_s, species);
                    let dq_drhoj = -m_factor * kb * dpb_dcj * species[j].inv_molar_mass;
                    if dq_drhoj != 0.0 {
                        for &(i, dnu_i) in &rxn.net_stoich {
                            jac_out[i * ns + j] += species[i].molar_mass * dnu_i * dq_drhoj;
                        }
                    }
                }
            }
        }
    }

    /// Advance densities isothermally for up to `dt` (s); check [`IntegrationStats::is_complete`].
    pub fn advance_isothermal(
        &self,
        rho_s: &mut [f64],
        t: f64,
        dt: f64,
        cfg: &StiffIntegratorConfig,
    ) -> IntegrationStats {
        let mut t_fixed = self.eos.guard_temperature(t).max(cfg.t_min_guard);
        self.advance_impl(rho_s, &mut t_fixed, dt, cfg, false)
    }

    /// Advance densities and temperature adiabatically at fixed volume for up to `dt` (s); check [`IntegrationStats::is_complete`].
    pub fn advance_adiabatic(
        &self,
        rho_s: &mut [f64],
        t: &mut f64,
        dt: f64,
        cfg: &StiffIntegratorConfig,
    ) -> IntegrationStats {
        *t = self.eos.guard_temperature(*t).max(cfg.t_min_guard);
        self.advance_impl(rho_s, t, dt, cfg, true)
    }

    fn advance_impl(
        &self,
        rho_s: &mut [f64],
        t: &mut f64,
        dt: f64,
        cfg: &StiffIntegratorConfig,
        adiabatic: bool,
    ) -> IntegrationStats {
        let ns = self.eos.num_species();
        assert_eq!(rho_s.len(), ns);
        if dt <= 0.0 || !dt.is_finite() {
            return IntegrationStats {
                advanced_time: 0.0,
                status: if dt == 0.0 {
                    IntegrationStatus::Complete
                } else {
                    IntegrationStatus::InvalidInput
                },
                substeps: 0,
                rejected_steps: 0,
                final_temperature: *t,
            };
        }
        let rho_tot: f64 = rho_s.iter().copied().sum();
        if rho_tot <= 0.0 || !rho_tot.is_finite() {
            return IntegrationStats {
                advanced_time: 0.0,
                status: IntegrationStatus::InvalidInput,
                substeps: 0,
                rejected_steps: 0,
                final_temperature: *t,
            };
        }

        let rho_e_target = if adiabatic {
            let mut re = 0.0;
            for (sp, &rs) in self.eos.species().iter().zip(rho_s.iter()) {
                re += rs * sp.internal_energy(*t);
            }
            re
        } else {
            0.0
        };
        let e_target = rho_e_target / rho_tot;

        if ns <= MAX_STACK_SPECIES {
            let mut omega = [0.0; MAX_STACK_SPECIES];
            let mut omega_p = [0.0; MAX_STACK_SPECIES];
            let mut omega_m = [0.0; MAX_STACK_SPECIES];
            let mut jac = [0.0; MAX_STACK_SPECIES * MAX_STACK_SPECIES];
            let mut mat = [0.0; MAX_STACK_SPECIES * MAX_STACK_SPECIES];
            let mut rhs = [0.0; MAX_STACK_SPECIES];
            let mut r_full = [0.0; MAX_STACK_SPECIES];
            let mut r_half = [0.0; MAX_STACK_SPECIES];
            let mut r_two = [0.0; MAX_STACK_SPECIES];
            let mut y_buf = [0.0; MAX_STACK_SPECIES];
            self.integrate_loop(
                rho_s,
                t,
                dt,
                rho_tot,
                e_target,
                cfg,
                adiabatic,
                &mut omega[..ns],
                &mut omega_p[..ns],
                &mut omega_m[..ns],
                &mut jac[..ns * ns],
                &mut mat[..ns * ns],
                &mut rhs[..ns],
                &mut r_full[..ns],
                &mut r_half[..ns],
                &mut r_two[..ns],
                &mut y_buf[..ns],
            )
        } else {
            let mut omega = vec![0.0; ns];
            let mut omega_p = vec![0.0; ns];
            let mut omega_m = vec![0.0; ns];
            let mut jac = vec![0.0; ns * ns];
            let mut mat = vec![0.0; ns * ns];
            let mut rhs = vec![0.0; ns];
            let mut r_full = vec![0.0; ns];
            let mut r_half = vec![0.0; ns];
            let mut r_two = vec![0.0; ns];
            let mut y_buf = vec![0.0; ns];
            self.integrate_loop(
                rho_s,
                t,
                dt,
                rho_tot,
                e_target,
                cfg,
                adiabatic,
                &mut omega,
                &mut omega_p,
                &mut omega_m,
                &mut jac,
                &mut mat,
                &mut rhs,
                &mut r_full,
                &mut r_half,
                &mut r_two,
                &mut y_buf,
            )
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn integrate_loop(
        &self,
        rho_s: &mut [f64],
        t: &mut f64,
        dt: f64,
        rho_tot: f64,
        e_target: f64,
        cfg: &StiffIntegratorConfig,
        adiabatic: bool,
        omega: &mut [f64],
        omega_p: &mut [f64],
        omega_m: &mut [f64],
        jac: &mut [f64],
        mat: &mut [f64],
        rhs: &mut [f64],
        r_full: &mut [f64],
        r_half: &mut [f64],
        r_two: &mut [f64],
        y_buf: &mut [f64],
    ) -> IntegrationStats {
        let ns = self.eos.num_species();
        let ne = self.eos.num_elements();
        let inv_rho = 1.0 / rho_tot;
        let mut elem0 = [0.0; MAX_ELEMENTS];
        if ne > 0 {
            self.eos.elemental_densities(rho_s, &mut elem0[..ne]);
        }

        self.production_rates(rho_s, *t, omega);
        let max_omega = omega.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let dt_min = (dt * cfg.dt_min_ratio).max(1e-30);
        let mut h = if max_omega > 0.0 {
            dt.min(0.05 * rho_tot / max_omega).max(dt_min)
        } else {
            dt
        };

        let mut elapsed = 0.0;
        let mut substeps = 0usize;
        let mut rejected_steps = 0usize;
        let neg_tol = -1e-16 * rho_tot;

        let status = loop {
            if elapsed >= dt {
                break IntegrationStatus::Complete;
            }
            if substeps >= cfg.max_substeps {
                break IntegrationStatus::MaxSubsteps;
            }
            let rem = dt - elapsed;
            if h > rem {
                h = rem;
            }

            let ok_full = self.point_implicit_step(
                rho_s, *t, h, adiabatic, omega, omega_p, omega_m, jac, mat, rhs, r_full,
            );
            let pos_full = ok_full && r_full.iter().all(|&v| v.is_finite() && v >= neg_tol);

            let half_h = 0.5 * h;
            let ok_h1 = pos_full
                && self.point_implicit_step(
                    rho_s, *t, half_h, adiabatic, omega, omega_p, omega_m, jac, mat, rhs, r_half,
                );
            let pos_h1 = ok_h1 && r_half.iter().all(|&v| v.is_finite() && v >= neg_tol);

            let t_mid = if pos_h1 && adiabatic {
                for i in 0..ns {
                    y_buf[i] = r_half[i].max(0.0) * inv_rho;
                }
                self.eos
                    .temperature_from_internal_energy(e_target, y_buf, *t)
                    .max(cfg.t_min_guard)
            } else {
                *t
            };

            let ok_h2 = pos_h1
                && self.point_implicit_step(
                    r_half, t_mid, half_h, adiabatic, omega, omega_p, omega_m, jac, mat, rhs, r_two,
                );
            let pos_h2 = ok_h2 && r_two.iter().all(|&v| v.is_finite() && v >= neg_tol);

            if !pos_h2 {
                rejected_steps += 1;
                h *= 0.5;
                if h < dt_min {
                    break IntegrationStatus::MinStep;
                }
                continue;
            }

            let mut max_err = 0.0_f64;
            for i in 0..ns {
                let scale = cfg.rtol * (rho_s[i].abs().max(r_two[i].abs()) + 1e-12 * rho_tot);
                let err = (r_two[i] - r_full[i]).abs() / scale;
                if err > max_err {
                    max_err = err;
                }
            }

            if max_err <= 1.0 || h <= dt_min * 1.01 {
                for i in 0..ns {
                    rho_s[i] = if r_two[i] < 0.0 { 0.0 } else { r_two[i] };
                }
                if ne > 0 {
                    self.project_elemental_conservation(rho_s, &elem0[..ne]);
                }
                if adiabatic {
                    for i in 0..ns {
                        y_buf[i] = rho_s[i] * inv_rho;
                    }
                    *t = self
                        .eos
                        .temperature_from_internal_energy(e_target, y_buf, t_mid)
                        .max(cfg.t_min_guard);
                }
                elapsed = if h == rem { dt } else { elapsed + h };
                substeps += 1;
                let factor = if max_err < 1e-12 {
                    4.0
                } else {
                    (0.9 / max_err.sqrt()).clamp(0.5, 4.0)
                };
                h = (h * factor).max(dt_min);
            } else {
                rejected_steps += 1;
                let factor = (0.8 / max_err.sqrt()).clamp(0.1, 0.5);
                h = (h * factor).max(dt_min);
            }
        };

        IntegrationStats {
            advanced_time: elapsed,
            status,
            substeps,
            rejected_steps,
            final_temperature: *t,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn point_implicit_step(
        &self,
        rho_s: &[f64],
        t: f64,
        h: f64,
        adiabatic: bool,
        omega: &mut [f64],
        omega_p: &mut [f64],
        omega_m: &mut [f64],
        jac: &mut [f64],
        mat: &mut [f64],
        rhs: &mut [f64],
        rho_next: &mut [f64],
    ) -> bool {
        let ns = self.eos.num_species();
        self.production_rates_and_jacobian(rho_s, t, omega, jac);

        if adiabatic {
            let mut rho_cv = 0.0;
            for (sp, &rs) in self.eos.species().iter().zip(rho_s.iter()) {
                if rs > 0.0 {
                    rho_cv += rs * sp.cv(t);
                }
            }
            if rho_cv > 0.0 {
                let dt_fd = (1e-5 * t).max(1e-3);
                self.production_rates(rho_s, t + dt_fd, omega_p);
                self.production_rates(rho_s, (t - dt_fd).max(self.eos.t_min_guard()), omega_m);
                let denom = (t + dt_fd) - (t - dt_fd).max(self.eos.t_min_guard());
                let inv_denom = 1.0 / denom;
                let inv_rho_cv = 1.0 / rho_cv;
                let species = self.eos.species();
                for i in 0..ns {
                    let domega_dt = (omega_p[i] - omega_m[i]) * inv_denom;
                    for j in 0..ns {
                        let dt_drhoj = -species[j].internal_energy(t) * inv_rho_cv;
                        jac[i * ns + j] += domega_dt * dt_drhoj;
                    }
                }
            }
        }

        for i in 0..ns {
            rhs[i] = h * omega[i];
            for j in 0..ns {
                mat[i * ns + j] = -h * jac[i * ns + j];
            }
            mat[i * ns + i] += 1.0;
        }

        if !solve_linear_system(ns, mat, rhs) {
            return false;
        }
        for i in 0..ns {
            rho_next[i] = rho_s[i] + rhs[i];
        }
        true
    }

    /// Remove floating-point linear-solver drift orthogonal to the elemental subspace via
    /// `W = diag(rho_s)` weighted minimum-norm projection (`rho_s == 0` entries stay exact zero).
    fn project_elemental_conservation(&self, rho_s: &mut [f64], elem0: &[f64]) {
        let ne = self.eos.num_elements();
        let species = self.eos.species();
        let elements = self.eos.elements();

        let mut elem_cur = [0.0; MAX_ELEMENTS];
        self.eos.elemental_densities(rho_s, &mut elem_cur[..ne]);
        let mut active_elems = [0usize; MAX_ELEMENTS];
        let mut na = 0usize;
        for (e, &v) in elem0.iter().enumerate().take(ne) {
            if v > 0.0 {
                active_elems[na] = e;
                na += 1;
            }
        }
        if na == 0 {
            return;
        }

        let mut gram = [0.0; MAX_ELEMENTS * MAX_ELEMENTS];
        let mut rhs = [0.0; MAX_ELEMENTS];
        for a in 0..na {
            let ea = active_elems[a];
            rhs[a] = elem_cur[ea] - elem0[ea];
            let ma = elements[ea].atomic_mass;
            for b in a..na {
                let eb = active_elems[b];
                let mb = elements[eb].atomic_mass;
                let mut sum = 0.0;
                for (sp, &rs) in species.iter().zip(rho_s.iter()) {
                    if rs > 0.0 {
                        let e_as = sp.elem_counts[ea] * ma * sp.inv_molar_mass;
                        let e_bs = sp.elem_counts[eb] * mb * sp.inv_molar_mass;
                        sum += rs * e_as * e_bs;
                    }
                }
                gram[a * na + b] = sum;
                gram[b * na + a] = sum;
            }
        }

        if !solve_linear_system(na, &mut gram[..na * na], &mut rhs[..na]) {
            return;
        }
        for (sp, rs) in species.iter().zip(rho_s.iter_mut()) {
            if *rs <= 0.0 {
                continue;
            }
            let mut dot = 0.0;
            for a in 0..na {
                let ea = active_elems[a];
                let e_as = sp.elem_counts[ea] * elements[ea].atomic_mass * sp.inv_molar_mass;
                dot += e_as * rhs[a];
            }
            let updated = *rs * (1.0 - dot);
            if updated >= 0.0 && updated.is_finite() {
                *rs = updated;
            }
        }
    }
}

#[inline]
fn pow_stoich(c: f64, nu: f64) -> f64 {
    if nu == 1.0 {
        c
    } else if nu == 2.0 {
        c * c
    } else if nu == 3.0 {
        c * c * c
    } else {
        c.powf(nu)
    }
}

#[inline]
fn conc_product(
    terms: &[(usize, f64)],
    rho_s: &[f64],
    species: &[crate::multispecies::SpeciesThermo],
) -> f64 {
    let mut prod = 1.0;
    for &(s, nu) in terms {
        let c = (rho_s[s].max(0.0)) * species[s].inv_molar_mass;
        if c == 0.0 {
            return 0.0;
        }
        prod *= pow_stoich(c, nu);
    }
    prod
}

#[inline]
fn conc_product_deriv(
    terms: &[(usize, f64)],
    target_pos: usize,
    nu_target: f64,
    rho_s: &[f64],
    species: &[crate::multispecies::SpeciesThermo],
) -> f64 {
    let mut prod = nu_target;
    for (idx, &(s, nu)) in terms.iter().enumerate() {
        let c = (rho_s[s].max(0.0)) * species[s].inv_molar_mass;
        if idx == target_pos {
            let exp = nu - 1.0;
            if exp == 0.0 {
                continue;
            } else if c == 0.0 {
                return 0.0;
            } else {
                prod *= pow_stoich(c, exp);
            }
        } else if c == 0.0 {
            return 0.0;
        } else {
            prod *= pow_stoich(c, nu);
        }
    }
    prod
}

/// In-place Gaussian elimination with partial pivoting; writes solution into `b`.
fn solve_linear_system(n: usize, a: &mut [f64], b: &mut [f64]) -> bool {
    for k in 0..n {
        let mut pivot_row = k;
        let mut pivot_abs = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > pivot_abs {
                pivot_abs = v;
                pivot_row = i;
            }
        }
        if !pivot_abs.is_finite() || pivot_abs < 1e-300 {
            return false;
        }
        if pivot_row != k {
            for j in k..n {
                a.swap(k * n + j, pivot_row * n + j);
            }
            b.swap(k, pivot_row);
        }
        let inv_diag = 1.0 / a[k * n + k];
        for i in (k + 1)..n {
            let factor = a[i * n + k] * inv_diag;
            if factor == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                a[i * n + j] -= factor * a[k * n + j];
            }
            b[i] -= factor * b[k];
        }
    }
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in (i + 1)..n {
            sum -= a[i * n + j] * b[j];
        }
        let sol = sum / a[i * n + i];
        if !sol.is_finite() {
            return false;
        }
        b[i] = sol;
    }
    true
}
