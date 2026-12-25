//! Reusable 5-species air (`N2`, `O2`, `NO`, `N`, `O`) two-temperature
//! (`T`, `T_v`) thermochemical nonequilibrium crate for `dev_field_efvm`.
//!
//! # Physics & Primary Sources
//!
//! - **Thermodynamics (`200–20,000 K`):** NASA Glenn 9-coefficient polynomials
//!   from McBride, Zehe & Gordon (**NASA/TP-2002-211556**, 2002) for standard-
//!   state Gibbs free energies and 298.15 K formation-energy anchoring, paired
//!   with Park (1993) / Gnoffo, Gupta & Shinn (1989) two-temperature energy
//!   decomposition `e_s(T, T_v) = e_tr,s(T) + e_ve,s(T_v)` where `e_tr,s(T)`
//!   has exact constant `c_v,tr = (5/2) R_s` (diatomic) / `(3/2) R_s` (atomic)
//!   and `e_ve,s(T_v) = e_v,s(T_v) + e_el,s(T_v)` separates electronic
//!   excitation into the `T_v` pool ([`thermo`]).
//! - **Vibrational relaxation (`V–T`):** Millikan & White (**J. Chem. Phys.**
//!   39(12):3209–3213, 1963) Landau–Teller correlation with Park (**JTHT**
//!   7(3):385–398, 1993) and Gnoffo, Gupta & Shinn (**NASA TP-2867**, 1989)
//!   high-temperature collision-limiting cross-section correction
//!   ([`relaxation`]).
//! - **Finite-rate chemistry:** Park (1993) Table 1 5-species air mechanism
//!   (3 third-body dissociations + 2 Zeldovich exchange reactions), two-
//!   temperature dissociation controlling temperature `T_a = T^s T_v^{1-s}`,
//!   exact thermodynamic equilibrium constants from NASA9 Gibbs free energy
//!   (Gupta et al., **NASA RP-1232**, 1990) plus optional Park (2001) Table 6
//!   curve fits, and non-preferential chemistry–vibration energy coupling
//!   ([`kinetics`]).
//! - **Independent equilibrium oracle:** Helmholtz/Gibbs free-energy
//!   minimization via elemental Lagrange multipliers using zero reaction rates
//!   ([`equilibrium`]).
//! - **Stiff 0-D integrators:** L-stable Point-Implicit Euler, 2nd-order ROS2
//!   Rosenbrock W-method, and 2nd-order Alexander SDIRK2 — all allocation-free
//!   and linear-invariant preserving ([`integrator`]).
//! - **GPU-aware SoA kernels:** Contiguous column storage [`soa::NoneqAir5Soa`]
//!   with cell-local, zero-allocation, atomic-free batch source and integration
//!   kernels ([`soa`]).
//!
//! Existing single-species `field_efvm_eos` / `field_efvm_solver` defaults are untouched.

#![allow(clippy::needless_range_loop)]

pub mod axisym_mesh;
pub mod axisym_solver;
pub mod equilibrium;
pub mod flow_state;
pub mod flux;
pub mod integrator;
pub mod kinetics;
pub mod relaxation;
pub mod soa;
pub mod thermo;

pub use grass_mpi;

use grass_app::{App, Plugin};
use grass_scheduler::{Res, ResMut};

pub use axisym_mesh::{AxisymFace, SphereAxisymMesh, SphereMeshConfig, NG};
pub use axisym_solver::{
    freestream_mach, noneq_axisym_step_system, NoneqAxisymConfig, NoneqAxisymSolver,
    NoneqAxisymSpherePlugin, NoneqDiagnostics, NoneqLimiter, NoneqStepMetrics, StagnationSample,
};
pub use equilibrium::{
    solve_adiabatic_equilibrium, solve_isothermal_equilibrium, EquilibriumState,
};
pub use flow_state::{NoneqConsVar, NoneqFlowSoa, NoneqPrimVar, NUM_CONS_VARS};
pub use flux::{
    compute_face_flux, flux_ausm_plus_up, flux_hllc, flux_rusanov, physical_flux_normal,
    NoneqFluxKind,
};
pub use integrator::{
    advance_adaptive, integrate_isothermal_landau_teller, step_fixed, AdvanceStats, BathState,
    IntegratorKind, StepError,
};
pub use kinetics::{
    chemistry_vibration_source, equilibrium_constant_kc, forward_rate_coeff,
    law_of_mass_action_residuals, source_jacobian_conserved, source_vector_at_temps,
    source_vector_conserved, species_production_rates, EquilibriumModel, KineticsConfig,
    NoneqAir5Config, ReactionSpec, NUM_REACTIONS, PARK1993_REACTIONS,
};
pub use relaxation::{
    isothermal_landau_teller_exact, landau_teller_source, millikan_white_ab,
    tau_park_collision_limit, tau_mw_pair, vibrational_relaxation_times, ParkHighTCorrection,
    RelaxationConfig,
};
pub use soa::{NoneqAir5Soa, NoneqAir5SourcesSoa};
pub use thermo::{
    elemental_densities, invert_t, invert_t_equilibrium, invert_tv, mixture_density,
    mixture_pressure, mixture_rho_cv_nasa9, mixture_rho_cv_tr, mixture_rho_cv_v,
    mixture_rho_cv_ve, mixture_rho_e_and_cv_ve, mixture_rho_e_el, mixture_rho_e_nasa9,
    mixture_rho_e_total, mixture_rho_e_tr, mixture_rho_e_ve, mixture_rho_ev, species_cp_nasa9,
    species_cp_over_r, species_cv_el, species_cv_nasa9, species_cv_tr, species_cv_ve,
    species_cv_vib, species_e_2t, species_e_el, species_e_nasa9, species_e_tr, species_e_ve,
    species_e_ve_and_cv_ve, species_ev, species_g_over_rt, species_h_nasa9, species_s_over_r,
    tv_from_single_species_ev, ElectronicLevel, Species, AVOGADRO, ELECTRONIC_LEVELS, ELEM_N,
    ELEM_O, INV_MOLAR_MASS, K_BOLTZMANN, MOLAR_MASS, M_ATOM_N, M_ATOM_O, NASA9_SPECIES,
    NUM_DIATOMICS, NUM_SPECIES, P_ATM, P_REF_STD, R_UNIVERSAL, SPECIES_CV_TR, SPECIES_E0,
    SPECIES_NAMES, SPECIES_R, THETA_V,
};

/// Resource holding the time-step parameters for the GRASS 0-D bath plugin.
#[derive(Debug, Clone, Copy)]
pub struct NoneqBathStepConfig {
    pub dt: f64,
    pub integrator: IntegratorKind,
    pub adaptive: bool,
    pub rtol: f64,
    pub dt_init: f64,
    pub max_substeps: usize,
}

impl Default for NoneqBathStepConfig {
    fn default() -> Self {
        Self {
            dt: 1.0e-7,
            integrator: IntegratorKind::Rosenbrock2,
            adaptive: true,
            rtol: 1.0e-6,
            dt_init: 1.0e-9,
            max_substeps: 100_000,
        }
    }
}

/// Reusable GRASS plugin registering a 5-species two-temperature 0-D heat bath
/// (`NoneqAir5Config`, `NoneqBathStepConfig`, `NoneqAir5Soa`) and advancing it
/// via an allocation-free SoA system.
pub struct NoneqAir5BathPlugin {
    pub config: NoneqAir5Config,
    pub step_config: NoneqBathStepConfig,
    pub initial_state: NoneqAir5Soa,
}

impl NoneqAir5BathPlugin {
    pub fn single_cell(
        config: NoneqAir5Config,
        step_config: NoneqBathStepConfig,
        state: BathState,
    ) -> Self {
        Self {
            config,
            step_config,
            initial_state: NoneqAir5Soa::from_uniform(1, state),
        }
    }
}

/// GRASS system advancing [`NoneqAir5Soa`] by one step of `step_cfg.dt`.
pub fn noneq_bath_advance_system(
    cfg: Res<NoneqAir5Config>,
    step_cfg: Res<NoneqBathStepConfig>,
    mut state: ResMut<NoneqAir5Soa>,
) {
    if step_cfg.adaptive {
        state
            .advance_adaptive_soa(
                step_cfg.dt,
                &cfg,
                step_cfg.integrator,
                step_cfg.rtol,
                step_cfg.dt_init,
                step_cfg.max_substeps,
            )
            .expect("noneq_bath_advance_system: adaptive stiff step failed");
    } else {
        state
            .advance_fixed_soa(step_cfg.dt, &cfg, step_cfg.integrator)
            .expect("noneq_bath_advance_system: fixed stiff step failed");
    }
}

impl Plugin for NoneqAir5BathPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(self.step_config);
        app.add_resource(self.initial_state.clone());
        app.add_update_system(noneq_bath_advance_system, field_core::MeshScheduleSet::Update);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["noneq_air5_bath"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nasa9_continuity_and_positive_cv_tr() {
        let _mpi = cfd_test_harness::serialize_mpi();
        for s in 0..NUM_SPECIES {
            // Check continuity across interval knots (1000 K and 6000 K)
            for &knot in &[1000.0, 6000.0] {
                let h_lo = species_h_nasa9(s, knot - 1e-6);
                let h_hi = species_h_nasa9(s, knot + 1e-6);
                let rel_h = (h_hi - h_lo).abs() / h_hi.abs().max(1.0);
                assert!(
                    rel_h < 1e-4,
                    "species {} enthalpy jump at {} K: rel={}",
                    SPECIES_NAMES[s],
                    knot,
                    rel_h
                );
                let g_lo = species_g_over_rt(s, knot - 1e-6);
                let g_hi = species_g_over_rt(s, knot + 1e-6);
                assert!(
                    (g_hi - g_lo).abs() < 1e-3,
                    "species {} g/RT jump at {} K: {}",
                    SPECIES_NAMES[s],
                    knot,
                    (g_hi - g_lo).abs()
                );
            }
            // Check standard Park (1993) / Gnoffo (1989) c_v,tr and 298.15 K NASA9 anchor
            let expected_cv = if s < NUM_DIATOMICS {
                2.5 * SPECIES_R[s]
            } else {
                1.5 * SPECIES_R[s]
            };
            assert!(
                (species_cv_tr(s, 5000.0) - expected_cv).abs() <= 1e-12 * expected_cv,
                "species {} cv_tr mismatch",
                SPECIES_NAMES[s]
            );
            let e_ref_nasa9 = species_e_nasa9(s, 298.15);
            let e_ref_2t = species_e_2t(s, 298.15, 298.15);
            assert!(
                (e_ref_2t - e_ref_nasa9).abs() <= 1e-12 * e_ref_nasa9.abs().max(1.0),
                "298.15 K formation energy mismatch for {}: {} vs {}",
                SPECIES_NAMES[s],
                e_ref_2t,
                e_ref_nasa9
            );
        }
    }

    #[test]
    fn frozen_gamma_exact_across_high_enthalpy_temperatures() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Pure diatomic dry air (79% N2, 21% O2) must retain exact gamma_f = 1.4
        // at all temperatures from 200 K through 30,000 K (no >8000 K drift).
        let x_air = [0.79, 0.21, 0.0, 0.0, 0.0];
        for &t in &[200.0, 300.0, 2000.0, 6000.0, 8000.0, 10_000.0, 15_000.0, 20_000.0, 30_000.0] {
            let cons = NoneqConsVar::from_rho_u_t_mole_fractions(0.01, 6000.0, t, x_air);
            let prim = cons.decode(t, 300.0);
            assert!(
                (prim.gamma_f - 1.4).abs() <= 1e-14,
                "diatomic air gamma_f drift at T={t} K: {:.16}",
                prim.gamma_f
            );
            assert!(
                (prim.t - t).abs() / t <= 1e-13,
                "invert_t drift at T={t} K: {} vs {t}",
                prim.t
            );
        }

        // Pure atomic N/O mixture must retain exact gamma_f = 5/3 at all temperatures.
        let x_atom = [0.0, 0.0, 0.0, 0.79, 0.21];
        let gamma_mono = 5.0 / 3.0;
        for &t in &[300.0, 4000.0, 10_000.0, 20_000.0] {
            let cons = NoneqConsVar::from_rho_u_t_mole_fractions(0.01, 6000.0, t, x_atom);
            let prim = cons.decode(t, 1000.0);
            assert!(
                (prim.gamma_f - gamma_mono).abs() <= 1e-14,
                "atomic mixture gamma_f drift at T={t} K: {:.16}",
                prim.gamma_f
            );
        }
    }

    #[test]
    fn electronic_ve_thermodynamic_consistency_and_derivatives() {
        let _mpi = cfd_test_harness::serialize_mpi();
        for s in 0..NUM_SPECIES {
            for &tv in &[250.0, 500.0, 1000.0, 3000.0, 6000.0, 10_000.0, 15_000.0, 20_000.0] {
                let e_el = species_e_el(s, tv);
                let cv_el = species_cv_el(s, tv);
                let e_ve = species_e_ve(s, tv);
                let cv_ve = species_cv_ve(s, tv);

                assert!(e_el >= 0.0 && e_el.is_finite(), "{} e_el invalid at {tv} K", SPECIES_NAMES[s]);
                assert!(cv_el >= 0.0 && cv_el.is_finite(), "{} cv_el invalid at {tv} K", SPECIES_NAMES[s]);
                assert!(e_ve >= e_el, "{} e_ve < e_el at {tv} K", SPECIES_NAMES[s]);
                assert!(cv_ve >= 0.0 && cv_ve.is_finite(), "{} cv_ve invalid at {tv} K", SPECIES_NAMES[s]);

                // Central finite-difference check of de_ve/dT_v == species_cv_ve(s, tv)
                let dt = (1e-4 * tv).max(1e-3);
                let fd_ve = (species_e_ve(s, tv + dt) - species_e_ve(s, tv - dt)) / (2.0 * dt);
                let scale = cv_ve.abs().max(SPECIES_R[s] * 1e-6);
                assert!(
                    (fd_ve - cv_ve).abs() <= 1e-6 * scale,
                    "{} de_ve/dTv mismatch at {tv} K: fd={fd_ve:.6e} vs analytic={cv_ve:.6e}",
                    SPECIES_NAMES[s]
                );

                // Central finite-difference check of de_tr/dT == species_cv_tr(s, tv)
                let fd_tr = (species_e_tr(s, tv + dt) - species_e_tr(s, tv - dt)) / (2.0 * dt);
                let cv_tr = species_cv_tr(s, tv);
                assert!(
                    (fd_tr - cv_tr).abs() <= 1e-9 * cv_tr,
                    "{} de_tr/dT mismatch at {tv} K: fd={fd_tr:.6e} vs analytic={cv_tr:.6e}",
                    SPECIES_NAMES[s]
                );
            }
        }

        // High-temperature atomic N and O electronic energy in e_ve(T) must match
        // NASA/TP-2002-211556 e_s^{NASA9}(T) within 0.5% of R_s*T across 1000..12000 K.
        for s in [Species::N as usize, Species::O as usize] {
            for &t in &[1000.0, 4000.0, 8000.0, 10_000.0, 12_000.0] {
                let e_2t = species_e_2t(s, t, t);
                let e_n9 = species_e_nasa9(s, t);
                let rel_rt = (e_2t - e_n9).abs() / (SPECIES_R[s] * t);
                assert!(
                    rel_rt < 0.005,
                    "atomic {} high-T electronic energy mismatch vs NASA9 at {t} K: |de|/(R_s T) = {rel_rt:.5}",
                    SPECIES_NAMES[s]
                );
            }
        }
    }

    #[test]
    fn newton_temperature_inversion_roundtrip() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mixtures: [[f64; NUM_SPECIES]; 5] = [
            [0.75, 0.21, 0.02, 0.01, 0.01], // 5-species reacting air
            [1.0, 0.0, 0.0, 0.0, 0.0],      // pure N2
            [0.0, 1.0, 0.0, 0.0, 0.0],      // pure O2
            [0.0, 0.0, 1.0, 0.0, 0.0],      // pure NO (low-lying spin-orbit state)
            [0.0, 0.0, 0.0, 0.5, 0.5],      // pure atomic N + O (electronic-only e_ve)
        ];
        for rho_s in mixtures {
            for &(t, tv) in &[(300.0, 300.0), (4000.0, 1000.0), (10_000.0, 3000.0), (15_000.0, 12_000.0)] {
                let st = BathState::from_rho_t_tv(rho_s, t, tv);
                for &guess in &[50.0, 500.0, tv * 1.001, 45_000.0] {
                    let tv_rec = invert_tv(&rho_s, st.rho_ev, guess);
                    assert!(
                        (tv_rec - tv).abs() / tv < 1e-11,
                        "tv_rec={tv_rec} vs {tv} (guess={guess}) for {rho_s:?}"
                    );
                }
                let t_rec = invert_t(&rho_s, st.rho_e - st.rho_ev, 1000.0);
                let teq_rec = invert_t_equilibrium(&rho_s, mixture_rho_e_total(&rho_s, t, t), 500.0);
                assert!((t_rec - t).abs() / t < 1e-12, "t_rec={t_rec} vs {t} for {rho_s:?}");
                assert!((teq_rec - t).abs() / t < 1e-12, "teq_rec={teq_rec} vs {t} for {rho_s:?}");
            }
        }
    }

    #[test]
    fn fused_ve_and_trace_species_skipping_exact() {
        let _mpi = cfd_test_harness::serialize_mpi();
        for s in 0..NUM_SPECIES {
            for &tv in &[50.0, 250.0, 500.0, 1000.0, 3000.0, 6000.0, 12_000.0, 20_000.0, 40_000.0] {
                let (e_f, cv_f) = species_e_ve_and_cv_ve(s, tv);
                let e_ref = species_ev(s, tv) + species_e_el(s, tv);
                let cv_ref = species_cv_vib(s, tv) + species_cv_el(s, tv);
                assert!(
                    (e_f - e_ref).abs() <= 1e-14 * e_ref.abs().max(1e-30),
                    "{} fused e_ve mismatch at {tv} K: {e_f:.16e} vs {e_ref:.16e}",
                    SPECIES_NAMES[s]
                );
                assert!(
                    (cv_f - cv_ref).abs() <= 1e-14 * cv_ref.abs().max(1e-30),
                    "{} fused cv_ve mismatch at {tv} K: {cv_f:.16e} vs {cv_ref:.16e}",
                    SPECIES_NAMES[s]
                );
            }
        }

        // Trace species at 1e-143 must produce identical results to exact 0.0
        let clean = [0.767, 0.233, 0.0, 0.0, 0.0];
        let trace = [0.767, 0.233, 1e-143, 1e-143, 1e-143];
        for &tv in &[293.0, 1500.0, 8000.0, 18_000.0] {
            let (e0, cv0) = mixture_rho_e_and_cv_ve(&clean, tv);
            let (e1, cv1) = mixture_rho_e_and_cv_ve(&trace, tv);
            assert_eq!(e0, e1);
            assert_eq!(cv0, cv1);
            let tv0 = invert_tv(&clean, e0, 300.0);
            let tv1 = invert_tv(&trace, e1, 300.0);
            assert_eq!(tv0, tv1);
            assert!((tv0 - tv).abs() / tv < 1e-12);
        }

        // Extreme low and high Tv targets (outside [50, 50000] K) must bracket lazily and converge
        let air = [0.75, 0.21, 0.02, 0.01, 0.01];
        for &tv in &[20.0, 65_000.0] {
            let target = mixture_rho_e_ve(&air, tv);
            let rec = invert_tv(&air, target, 1000.0);
            assert!(
                (rec - tv).abs() / tv < 1e-11,
                "extreme tv={tv} K inversion failed: rec={rec}"
            );
        }
    }

    #[test]
    fn millikan_white_and_park_high_t_sanity() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Check Millikan & White (1963) Eq. (5) slopes:
        // N2-N2 (mu=14.0067, theta=3395 K) -> 221.53; O2-O2 (mu=15.9994, theta=2273 K) -> 138.67
        let (a_n2, _) = millikan_white_ab(0, 0, true);
        let (a_o2, _) = millikan_white_ab(1, 1, true);
        assert!((a_n2 - 221.53).abs() < 0.2, "a_n2 = {a_n2}");
        assert!((a_o2 - 138.67).abs() < 0.2, "a_o2 = {a_o2}");

        // At 15,000 K, Park collision-limiting time must exceed pure Millikan-White
        let st = BathState::from_p_mole_fractions_t_tv(101_325.0, [0.79, 0.21, 0.0, 0.0, 0.0], 15_000.0, 300.0);
        let tau_mw = vibrational_relaxation_times(
            &st.rho_s,
            15_000.0,
            &RelaxationConfig {
                high_t_correction: ParkHighTCorrection::None,
                use_park1993_no_override: true,
            },
        );
        let tau_park = vibrational_relaxation_times(&st.rho_s, 15_000.0, &RelaxationConfig::default());
        assert!(tau_park[0] > tau_mw[0], "Park high-T correction must increase tau_N2 at 15000 K");
        assert!(tau_park[1] > tau_mw[1], "Park high-T correction must increase tau_O2 at 15000 K");
    }

    #[test]
    fn stoichiometric_conservation_of_source_rates() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let rho_s = [0.60, 0.15, 0.08, 0.09, 0.08];
        let omega = species_production_rates(&rho_s, 8000.0, 4000.0, &KineticsConfig::default());
        let sum_mass: f64 = omega.iter().sum();
        let max_rate = omega.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        assert!(max_rate > 1.0, "expected active chemistry at 8000 K");
        assert!(sum_mass.abs() <= 1e-14 * max_rate, "mass rate leak: {sum_mass}");

        let (dn_elem, do_elem) = {
            let mut mn = 0.0;
            let mut mo = 0.0;
            for s in 0..NUM_SPECIES {
                let c = omega[s] * INV_MOLAR_MASS[s];
                mn += ELEM_N[s] * c;
                mo += ELEM_O[s] * c;
            }
            (mn * M_ATOM_N, mo * M_ATOM_O)
        };
        assert!(dn_elem.abs() <= 1e-14 * max_rate, "N elem rate leak: {dn_elem}");
        assert!(do_elem.abs() <= 1e-14 * max_rate, "O elem rate leak: {do_elem}");
    }

    #[test]
    fn equilibrium_constants_gibbs_vs_park2001_agreement() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Verify NASA9 Gibbs K_c and Park (2001) Table 6 K_e agree closely at 3000, 6000, 10000 K
        for &t in &[3000.0, 6000.0, 10000.0] {
            for r in 0..NUM_REACTIONS {
                let kc_g = equilibrium_constant_kc(r, t, EquilibriumModel::GibbsFromThermo);
                let kc_p = equilibrium_constant_kc(r, t, EquilibriumModel::Park2001CurveFit);
                let log_diff = (kc_g / kc_p).ln().abs();
                assert!(
                    log_diff < 0.25,
                    "rxn {} at T={} K: kc_gibbs={:e} vs kc_park={:e} (|ln ratio|={})",
                    PARK1993_REACTIONS[r].name,
                    t,
                    kc_g,
                    kc_p,
                    log_diff
                );
            }
        }
    }

    #[test]
    fn independent_gibbs_minimization_satisfies_law_of_mass_action() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let st0 = BathState::from_p_mole_fractions_t_tv(101_325.0, [0.79, 0.21, 0.0, 0.0, 0.0], 6000.0, 6000.0);
        let eq = solve_adiabatic_equilibrium(&st0.rho_s, st0.rho_e, 6000.0);
        assert!(eq.elem_residual < 1e-13, "elem_residual={}", eq.elem_residual);
        assert!(eq.energy_residual < 1e-12, "energy_residual={}", eq.energy_residual);
        let lma = law_of_mass_action_residuals(&eq.rho_s, eq.t_eq, EquilibriumModel::GibbsFromThermo);
        for (r, &res) in lma.iter().enumerate() {
            assert!(res < 1e-11, "LMA residual for rxn {r} = {res}");
        }
    }

    #[test]
    fn isothermal_landau_teller_ros2_second_order() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let rel_cfg = RelaxationConfig::default();
        let (ev_exact, _, tau_v) = isothermal_landau_teller_exact(0, 5000.0, 101_325.0, 300.0, 2.0 * tau_v_n2(), &rel_cfg);
        let t_end = 2.0 * tau_v;
        let (ev_ex, _, _) = isothermal_landau_teller_exact(0, 5000.0, 101_325.0, 300.0, t_end, &rel_cfg);
        let _ = ev_exact;
        let (ev_16, _) = integrate_isothermal_landau_teller(0, 5000.0, 101_325.0, 300.0, t_end, 16, &rel_cfg, IntegratorKind::Rosenbrock2);
        let (ev_32, _) = integrate_isothermal_landau_teller(0, 5000.0, 101_325.0, 300.0, t_end, 32, &rel_cfg, IntegratorKind::Rosenbrock2);
        let e16 = (ev_16 - ev_ex).abs() / ev_ex;
        let e32 = (ev_32 - ev_ex).abs() / ev_ex;
        let order = (e16 / e32).log2();
        assert!(order > 1.9, "expected ~2nd order for ROS2, got {order}");
    }

    fn tau_v_n2() -> f64 {
        let st = BathState::from_p_mole_fractions_t_tv(101_325.0, [1.0, 0.0, 0.0, 0.0, 0.0], 5000.0, 300.0);
        vibrational_relaxation_times(&st.rho_s, 5000.0, &RelaxationConfig::default())[0]
    }

    #[test]
    fn reacting_air_0d_bath_converges_to_gibbs_equilibrium_and_soa_matches() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let cfg = NoneqAir5Config::default();
        let st0 = BathState::from_p_mole_fractions_t_tv(
            101_325.0,
            [0.79, 0.21, 0.0, 0.0, 0.0],
            6000.0,
            1000.0,
        );
        let eq = solve_adiabatic_equilibrium(&st0.rho_s, st0.rho_e, st0.t);

        let mut st = st0;
        advance_adaptive(&mut st, 1.0e-1, &cfg, IntegratorKind::Rosenbrock2, 1e-6, 1e-10, 200_000)
            .expect("adaptive bath failed");

        // Conservation checks
        let rho0 = st0.density();
        let rho1 = st.density();
        assert!((rho1 - rho0).abs() / rho0 < 1e-13, "mass drift");
        let (n0, o0) = elemental_densities(&st0.rho_s);
        let (n1, o1) = elemental_densities(&st.rho_s);
        assert!((n1 - n0).abs() / n0 < 1e-13, "N elem drift");
        assert!((o1 - o0).abs() / o0 < 1e-13, "O elem drift");
        let e1 = mixture_rho_e_total(&st.rho_s, st.t, st.tv);
        assert!((e1 - st0.rho_e).abs() / st0.rho_e.abs() < 1e-12, "energy drift");

        // Thermal & chemical equilibrium checks
        assert!((st.t - st.tv).abs() / st.t < 1e-6, "T={:.3} Tv={:.3}", st.t, st.tv);
        assert!((st.t - eq.t_eq).abs() / eq.t_eq < 1e-5, "T={:.3} vs eq={:.3}", st.t, eq.t_eq);
        for s in 0..NUM_SPECIES {
            assert!(st.rho_s[s] > 0.0, "species {} non-positive", SPECIES_NAMES[s]);
            let dy = (st.rho_s[s] / rho1 - eq.mass_fractions[s]).abs();
            assert!(dy < 1e-5, "species {} Y={:.6} vs eq={:.6}", SPECIES_NAMES[s], st.rho_s[s] / rho1, eq.mass_fractions[s]);
        }

        // SoA 4-cell batch equivalence
        let mut soa = NoneqAir5Soa::from_uniform(4, st0);
        soa.advance_adaptive_soa(1.0e-1, &cfg, IntegratorKind::Rosenbrock2, 1e-6, 1e-10, 200_000)
            .expect("SoA advance failed");
        for i in 0..4 {
            let c = soa.get_cell(i);
            assert!((c.t - st.t).abs() < 1e-12);
            assert!((c.tv - st.tv).abs() < 1e-12);
        }
    }

    #[test]
    fn axisym_sphere_mesh_exact_gcl_and_flux_consistency() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mcfg = SphereMeshConfig::new(0.007, 16, 16);
        let mesh = SphereAxisymMesh::new(mcfg, 0, 1);

        // 1. Exact Geometric Conservation Law: sum(A_z) == 0 and sum(A_r) == 2*pi * area_2d
        for j in 0..mesh.nj {
            for i in 0..mesh.ni {
                let f_xlo = mesh.face_xi[j * (mesh.ni + 1) + i];
                let f_xhi = mesh.face_xi[j * (mesh.ni + 1) + i + 1];
                let f_tlo = mesh.face_th[j * mesh.ni + i];
                let f_thi = mesh.face_th[(j + 1) * mesh.ni + i];
                let sum_az = f_xhi.az - f_xlo.az + f_thi.az - f_tlo.az;
                let sum_ar = f_xhi.ar - f_xlo.ar + f_thi.ar - f_tlo.ar;
                let cid = mesh.cell_id(i, j);
                let target_ar = std::f64::consts::TAU * mesh.area_2d[cid];
                let scale = target_ar.max(1e-12);
                assert!(sum_az.abs() <= 1e-13 * scale, "GCL z-leak at ({i},{j}): {sum_az}");
                assert!(
                    (sum_ar - target_ar).abs() <= 1e-13 * scale,
                    "GCL r-leak at ({i},{j}): {sum_ar} vs {target_ar}"
                );
            }
        }

        // 2. Multi-species flux consistency: uniform state == physical flux, wall mirror == 0 mass flux
        let u_fs = NoneqConsVar::from_rho_u_t_mole_fractions(
            0.05,
            3500.0,
            293.0,
            [0.79, 0.21, 0.0, 0.0, 0.0],
        );
        let p_fs = u_fs.decode(293.0, 293.0);
        let (nz, nr) = (-0.6, 0.8);
        let f_phys = physical_flux_normal(&p_fs, nz, nr);
        for kind in [NoneqFluxKind::AusmPlusUp, NoneqFluxKind::Hllc, NoneqFluxKind::Rusanov] {
            let f_num = compute_face_flux(&p_fs, &p_fs, nz, nr, kind);
            let sum_sp: f64 = f_num.rho_s.iter().sum();
            let sum_ph: f64 = f_phys.rho_s.iter().sum();
            assert!((sum_sp - sum_ph).abs() <= 1e-12 * sum_ph.abs().max(1.0));
            assert!((f_num.rho_u - f_phys.rho_u).abs() <= 1e-12 * f_phys.rho_u.abs().max(1.0));
            assert!((f_num.rho_e_tot - f_phys.rho_e_tot).abs() <= 1e-11 * f_phys.rho_e_tot.abs().max(1.0));

            // Mirror wall must yield identically zero mass & energy flux
            let p_mir = p_fs.mirror_normal(nz, nr);
            let f_wall = compute_face_flux(&p_mir, &p_fs, nz, nr, kind);
            let wall_mass: f64 = f_wall.rho_s.iter().sum();
            assert!(
                wall_mass.abs() <= 1e-12 * p_fs.rho * p_fs.a_f,
                "wall mass leak for {}: {wall_mass}",
                kind.name()
            );
        }
    }

    #[test]
    fn axisym_sphere_freestream_and_short_shock_positivity() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let u_fs = NoneqConsVar::from_rho_u_t_mole_fractions(
            0.05714,
            3490.0,
            293.0,
            [0.79, 0.21, 0.0, 0.0, 0.0],
        );
        let cfg = NoneqAxisymConfig {
            mesh: SphereMeshConfig::new(0.007, 16, 16),
            thermo_kinetics: NoneqAir5Config::default(),
            flux: NoneqFluxKind::AusmPlusUp,
            limiter: NoneqLimiter::Minmod,
            cfl: 0.4,
            enable_sources: true,
            freestream: u_fs,
            t_inf: 293.0,
        };
        let mut app = App::new();
        app.add_plugins(field_core::CommPlugin)
            .add_plugins(NoneqAxisymSpherePlugin::new(cfg, 0, 1));
        app.prepare();
        for _ in 0..25 {
            app.run();
            let m = app.get_resource_ref::<NoneqStepMetrics>().expect("metrics");
            assert!(m.dt > 0.0 && m.dt.is_finite());
        }
        let comm = app.get_resource_ref::<grass_mpi::CommResource>().expect("comm");
        let solver = app.get_resource_ref::<NoneqAxisymSolver>().expect("solver");
        let diag = solver.diagnostics(&comm, 0.0, 0.0);
        assert!(!diag.any_nonfinite, "NaN/Inf detected");
        assert!(diag.min_rho_s >= 0.0, "negative species density: {}", diag.min_rho_s);
        assert!(diag.min_t > 50.0 && diag.min_tv > 50.0, "invalid temp: T={} Tv={}", diag.min_t, diag.min_tv);
        assert!(diag.max_src_mass_drift < 1e-12, "src mass drift: {}", diag.max_src_mass_drift);
        assert!(diag.max_src_elem_n_drift < 1e-12, "src N drift: {}", diag.max_src_elem_n_drift);
        assert!(diag.max_src_elem_o_drift < 1e-12, "src O drift: {}", diag.max_src_elem_o_drift);
    }
}
