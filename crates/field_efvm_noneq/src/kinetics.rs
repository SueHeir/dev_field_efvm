//! Park (1993) 5-species air finite-rate chemical kinetics and two-temperature
//! vibration–dissociation coupling.
//!
//! # Primary sources
//!
//! 1. **Park (1993):**
//!    C. Park, *Review of Chemical-Kinetic Problems of Future NASA Missions,
//!    I: Earth Entries*, **J. Thermophys. Heat Transfer** 7(3):385–398 (1993),
//!    Table 1 (5-species neutral air reaction rates, third-body efficiencies,
//!    and two-temperature dissociation controlling temperature `T_a = T^s T_v^{1-s}`).
//! 2. **Park, Jaffe & Partridge (2001):**
//!    C. Park, R. L. Jaffe, and H. Partridge, *Chemical-Kinetic Parameters of
//!    Hyperbolic Earth Entry*, **J. Thermophys. Heat Transfer** 15(1):76–90
//!    (2001), Tables 5 & 6 (Park 1993 forward rates and equilibrium constant
//!    curve fits `K_e = exp(A1/Z + A2 + A3 ln Z + A4 Z + A5 Z^2)`, `Z = 10000/T`).
//! 3. **Gupta, Yos, Thompson & Lee (1990):**
//!    **NASA RP-1232**, Eqs. (10c)–(13) (thermodynamic equilibrium constants from
//!    species Gibbs free energy polynomials).
//! 4. **Gnoffo, Gupta & Shinn (1989):**
//!    **NASA TP-2867**, Eq. (19) (non-preferential chemistry–vibration energy
//!    coupling `Q_{c-v} = sum_{s < 3} omega_dot_s * e_v,s(T_v)`).

use crate::relaxation::{landau_teller_source, RelaxationConfig};
use crate::thermo::{
    invert_t, invert_tv_with_species_e_ve, species_e_ve, species_e_ve_and_cv_ve, species_g_over_rt,
    INV_MOLAR_MASS, MOLAR_MASS, NUM_SPECIES, P_REF_STD, R_UNIVERSAL,
};

/// Number of elementary reversible reactions in Park's 5-species air mechanism.
pub const NUM_REACTIONS: usize = 5;

/// Equilibrium constant formulation used for reverse rates `k_b = k_f(T) / K_c(T)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EquilibriumModel {
    /// Exact thermodynamic equilibrium constant from NASA/TP-2002-211556
    /// standard-state Gibbs free energies:
    /// `K_c,r(T) = exp(-Delta G°_r(T) / (R_u T)) * (p° / (R_u T))^{Delta nu_r}`.
    /// Guarantees exact detailed balance and exact agreement with independent
    /// Gibbs free-energy minimization (Gupta 1990; NASA/TP-2002-211556).
    GibbsFromThermo,
    /// Park, Jaffe & Partridge (2001), Table 6 curve fits
    /// `K_e = exp(A1/Z + A2 + A3 ln Z + A4 Z + A5 Z^2)` (`Z = 10_000 / T`)
    /// converted to SI `[mol/m^3]^{Delta nu_r}`. Provided for legacy comparison.
    Park2001CurveFit,
}

/// Configuration for the 5-species Park (1993) kinetics model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KineticsConfig {
    /// Enable finite-rate chemical reactions (set `false` for pure V-T relaxation).
    pub enable_chemistry: bool,
    /// Exponent `s` in Park's dissociation controlling temperature `T_a = T^s T_v^{1-s}`.
    /// Default `0.5` (`T_a = sqrt(T * T_v)`, Park 1993 / Park 2001 Table 5).
    pub park_s: f64,
    /// Equilibrium constant model for reverse rates (default: `GibbsFromThermo`).
    pub equilibrium_model: EquilibriumModel,
}

impl Default for KineticsConfig {
    fn default() -> Self {
        Self {
            enable_chemistry: true,
            park_s: 0.5,
            equilibrium_model: EquilibriumModel::GibbsFromThermo,
        }
    }
}

/// Combined thermochemical nonequilibrium model configuration.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct NoneqAir5Config {
    pub relaxation: RelaxationConfig,
    pub kinetics: KineticsConfig,
}

/// Park (1993) Table 1 elementary reaction descriptor in SI units.
/// Forward rate: `k_f(T_a) = c_si * T_a^n * exp(-theta_d / T_a)` [m^3/(mol·s)].
#[derive(Debug, Clone, Copy)]
pub struct ReactionSpec {
    pub name: &'static str,
    /// Reactant stoichiometric coefficients `nu'_{s,r}` for `[N2, O2, NO, N, O]`.
    pub nu_react: [f64; NUM_SPECIES],
    /// Product stoichiometric coefficients `nu''_{s,r}` for `[N2, O2, NO, N, O]`.
    pub nu_prod: [f64; NUM_SPECIES],
    /// True for third-body dissociation reactions (`A + M <-> B + C + M`).
    pub is_dissociation: bool,
    /// Third-body efficiencies `alpha_{r,m}` for `[N2, O2, NO, N, O]`.
    pub third_body_eff: [f64; NUM_SPECIES],
    /// Pre-exponential factor `C` converted from CGS `cm^3/(mol·s)` to SI `m^3/(mol·s)`.
    pub c_si: f64,
    /// Temperature exponent `n`.
    pub n: f64,
    /// Activation temperature `theta_d = E_a / R_u` [K].
    pub theta_d: f64,
}

/// Park (1993) 5-species air reaction mechanism (Table 1, JTHT 7(3):385–398).
///
/// Species order: `[0: N2, 1: O2, 2: NO, 3: N, 4: O]`.
pub const PARK1993_REACTIONS: [ReactionSpec; NUM_REACTIONS] = [
    // R0: N2 + M <-> 2 N + M
    // M = {N2, O2, NO}: C = 7.0e21 cm^3/(mol·s) = 7.0e15 m^3/(mol·s)
    // M = {N, O}:       C = 3.0e22 cm^3/(mol·s) = 3.0e16 m^3/(mol·s) (eff = 30/7)
    ReactionSpec {
        name: "N2 + M <-> 2N + M",
        nu_react: [1.0, 0.0, 0.0, 0.0, 0.0],
        nu_prod: [0.0, 0.0, 0.0, 2.0, 0.0],
        is_dissociation: true,
        third_body_eff: [1.0, 1.0, 1.0, 30.0 / 7.0, 30.0 / 7.0],
        c_si: 7.0e15,
        n: -1.6,
        theta_d: 113_200.0,
    },
    // R1: O2 + M <-> 2 O + M
    // M = {N2, O2, NO}: C = 2.0e21 cm^3/(mol·s) = 2.0e15 m^3/(mol·s)
    // M = {N, O}:       C = 1.0e22 cm^3/(mol·s) = 1.0e16 m^3/(mol·s) (eff = 5.0)
    ReactionSpec {
        name: "O2 + M <-> 2O + M",
        nu_react: [0.0, 1.0, 0.0, 0.0, 0.0],
        nu_prod: [0.0, 0.0, 0.0, 0.0, 2.0],
        is_dissociation: true,
        third_body_eff: [1.0, 1.0, 1.0, 5.0, 5.0],
        c_si: 2.0e15,
        n: -1.5,
        theta_d: 59_500.0,
    },
    // R2: NO + M <-> N + O + M
    // M = {N2, O2}:     C = 5.0e15 cm^3/(mol·s) = 5.0e9  m^3/(mol·s)
    // M = {NO, N, O}:   C = 1.1e17 cm^3/(mol·s) = 1.1e11 m^3/(mol·s) (eff = 22.0)
    ReactionSpec {
        name: "NO + M <-> N + O + M",
        nu_react: [0.0, 0.0, 1.0, 0.0, 0.0],
        nu_prod: [0.0, 0.0, 0.0, 1.0, 1.0],
        is_dissociation: true,
        third_body_eff: [1.0, 1.0, 22.0, 22.0, 22.0],
        c_si: 5.0e9,
        n: 0.0,
        theta_d: 75_500.0,
    },
    // R3 (Zeldovich 1): N2 + O <-> NO + N
    // C = 6.4e17 cm^3/(mol·s) = 6.4e11 m^3/(mol·s), n = -1.0, theta_d = 38_400 K
    ReactionSpec {
        name: "N2 + O <-> NO + N",
        nu_react: [1.0, 0.0, 0.0, 0.0, 1.0],
        nu_prod: [0.0, 0.0, 1.0, 1.0, 0.0],
        is_dissociation: false,
        third_body_eff: [0.0; NUM_SPECIES],
        c_si: 6.4e11,
        n: -1.0,
        theta_d: 38_400.0,
    },
    // R4 (Zeldovich 2): NO + O <-> O2 + N
    // C = 8.4e12 cm^3/(mol·s) = 8.4e6 m^3/(mol·s), n = 0.0, theta_d = 19_450 K
    ReactionSpec {
        name: "NO + O <-> O2 + N",
        nu_react: [0.0, 0.0, 1.0, 0.0, 1.0],
        nu_prod: [0.0, 1.0, 0.0, 1.0, 0.0],
        is_dissociation: false,
        third_body_eff: [0.0; NUM_SPECIES],
        c_si: 8.4e6,
        n: 0.0,
        theta_d: 19_450.0,
    },
];

/// Park, Jaffe & Partridge (2001) Table 6 equilibrium-constant fit coefficients
/// `[A1, A2, A3, A4, A5]` for `K_e = exp(A1/Z + A2 + A3 ln Z + A4 Z + A5 Z^2)`
/// with `Z = 10_000 / T`.
const PARK2001_EQ_N2: [f64; 5] = [-3.293_682, 0.998_998, -8.237_028, -5.526_183, -0.582_174];
const PARK2001_EQ_O2: [f64; 5] = [1.578_640, 2.688_744, 4.215_573, -8.091_354, 0.174_260];
const PARK2001_EQ_N2_O: [f64; 5] = [-3.032_189, 0.078_468, -7.693_047, 1.411_299, -0.517_448];
const PARK2001_EQ_NO_O: [f64; 5] = [-1.840_133, -1.768_215, -4.759_554, 1.153_872, -0.238_985];

#[inline]
fn eval_park2001_ke_cgs(a: &[f64; 5], t: f64) -> f64 {
    let z = 10_000.0 / t.max(500.0);
    let ln_ke = (a[0] / z + a[1] + a[2] * z.ln() + a[3] * z + a[4] * z * z).clamp(-700.0, 700.0);
    ln_ke.exp()
}

/// Forward reaction rate coefficient `k_f,r(T_a)` [m^3/(mol·s)].
#[inline]
pub fn forward_rate_coeff(r: usize, t_a: f64) -> f64 {
    let rxn = &PARK1993_REACTIONS[r];
    let t_safe = t_a.max(100.0);
    let exponent = (-rxn.theta_d / t_safe).clamp(-700.0, 0.0);
    rxn.c_si * t_safe.powf(rxn.n) * exponent.exp()
}

/// Concentration equilibrium constant `K_c,r(T)` in SI units:
/// `[mol/m^3]` for dissociation reactions (`r = 0, 1, 2`) and dimensionless for
/// exchange reactions (`r = 3, 4`).
#[inline]
pub fn equilibrium_constant_kc(r: usize, t: f64, model: EquilibriumModel) -> f64 {
    let rxn = &PARK1993_REACTIONS[r];
    let t_safe = t.max(100.0);
    match model {
        EquilibriumModel::GibbsFromThermo => {
            let mut delta_g_over_rt = 0.0;
            let mut delta_nu = 0.0;
            for s in 0..NUM_SPECIES {
                let dnu = rxn.nu_prod[s] - rxn.nu_react[s];
                if dnu != 0.0 {
                    delta_g_over_rt += dnu * species_g_over_rt(s, t_safe);
                    delta_nu += dnu;
                }
            }
            let kp = (-delta_g_over_rt).clamp(-700.0, 700.0).exp();
            if delta_nu == 0.0 {
                kp
            } else {
                kp * (P_REF_STD / (R_UNIVERSAL * t_safe)).powf(delta_nu)
            }
        }
        EquilibriumModel::Park2001CurveFit => match r {
            0 => eval_park2001_ke_cgs(&PARK2001_EQ_N2, t_safe) * 1.0e6,
            1 => eval_park2001_ke_cgs(&PARK2001_EQ_O2, t_safe) * 1.0e6,
            2 => {
                // Detailed-balance cyclic consistency: K_c(NO+M) = K_c(N2+M) / K_c(N2+O).
                let k_n2 = eval_park2001_ke_cgs(&PARK2001_EQ_N2, t_safe) * 1.0e6;
                let k_n2o = eval_park2001_ke_cgs(&PARK2001_EQ_N2_O, t_safe);
                k_n2 / k_n2o.max(1e-300)
            }
            3 => eval_park2001_ke_cgs(&PARK2001_EQ_N2_O, t_safe),
            4 => eval_park2001_ke_cgs(&PARK2001_EQ_NO_O, t_safe),
            _ => unreachable!(),
        },
    }
}

/// Controlling temperature `T_a` [K] for reaction `r`.
#[inline]
pub fn reaction_controlling_temperature(r: usize, t: f64, tv: f64, park_s: f64) -> f64 {
    if PARK1993_REACTIONS[r].is_dissociation {
        t.max(100.0).powf(park_s) * tv.max(100.0).powf(1.0 - park_s)
    } else {
        t.max(100.0)
    }
}

/// Compute net species mass production rates `omega_dot_s` [kg/(m³·s)] for all
/// 5 species `[N2, O2, NO, N, O]`.
///
/// Exact conservation identities guaranteed by stoichiometry:
/// - `sum_s omega_dot_s == 0` (total mass)
/// - `sum_s ELEM_N[s] * omega_dot_s / M_s == 0` (elemental N)
/// - `sum_s ELEM_O[s] * omega_dot_s / M_s == 0` (elemental O)
#[inline]
pub fn species_production_rates(
    rho_s: &[f64; NUM_SPECIES],
    t: f64,
    tv: f64,
    cfg: &KineticsConfig,
) -> [f64; NUM_SPECIES] {
    if !cfg.enable_chemistry {
        return [0.0; NUM_SPECIES];
    }

    let mut c_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        c_s[s] = rho_s[s].max(0.0) * INV_MOLAR_MASS[s];
    }

    let mut molar_omega = [0.0; NUM_SPECIES];

    for r in 0..NUM_REACTIONS {
        let rxn = &PARK1993_REACTIONS[r];
        let t_a = reaction_controlling_temperature(r, t, tv, cfg.park_s);
        let kf = forward_rate_coeff(r, t_a);
        let kf_t = forward_rate_coeff(r, t);
        let kc = equilibrium_constant_kc(r, t, cfg.equilibrium_model);
        let kb = if kc > 1e-300 { kf_t / kc } else { 0.0 };

        let q_r = if rxn.is_dissociation {
            let mut m_eff = 0.0;
            for m in 0..NUM_SPECIES {
                m_eff += rxn.third_body_eff[m] * c_s[m];
            }
            let (prod_f, prod_b) = match r {
                0 => (c_s[0], c_s[3] * c_s[3]),
                1 => (c_s[1], c_s[4] * c_s[4]),
                2 => (c_s[2], c_s[3] * c_s[4]),
                _ => unreachable!(),
            };
            m_eff * (kf * prod_f - kb * prod_b)
        } else {
            let (prod_f, prod_b) = match r {
                3 => (c_s[0] * c_s[4], c_s[2] * c_s[3]), // N2 + O <-> NO + N
                4 => (c_s[2] * c_s[4], c_s[1] * c_s[3]), // NO + O <-> O2 + N
                _ => unreachable!(),
            };
            kf * prod_f - kb * prod_b
        };

        for s in 0..NUM_SPECIES {
            let dnu = rxn.nu_prod[s] - rxn.nu_react[s];
            if dnu != 0.0 {
                molar_omega[s] += dnu * q_r;
            }
        }
    }

    let mut mass_omega = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        mass_omega[s] = molar_omega[s] * MOLAR_MASS[s];
    }
    mass_omega
}

/// Chemistry–vibro-electronic energy coupling source term `Q_{c-ve}` [W/m³]
/// using the non-preferential model (Gnoffo, Gupta & Shinn 1989, Eqs. 16–19):
/// `Q_{c-ve} = sum_{s=0}^{4} omega_dot_s * e_{ve,s}(T_v)`.
#[inline]
pub fn chemistry_vibration_source(omega_dot: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    let mut q = 0.0;
    for s in 0..NUM_SPECIES {
        let w = omega_dot[s];
        if w != 0.0 {
            q += w * species_e_ve(s, tv);
        }
    }
    q
}

/// Full 6-component 0-D source vector `S(U) = [omega_dot_0..4, Q_{T-v} + Q_{c-v}]`
/// at conserved state `(rho_s, rho_ev)` and decoded temperatures `(t, tv)`.
#[inline]
pub fn source_vector_at_temps(
    rho_s: &[f64; NUM_SPECIES],
    t: f64,
    tv: f64,
    cfg: &NoneqAir5Config,
) -> [f64; 6] {
    let omega = species_production_rates(rho_s, t, tv, &cfg.kinetics);
    let q_tv = landau_teller_source(rho_s, t, tv, &cfg.relaxation);
    let q_cv = chemistry_vibration_source(&omega, tv);
    [
        omega[0],
        omega[1],
        omega[2],
        omega[3],
        omega[4],
        q_tv + q_cv,
    ]
}

#[inline]
fn chemistry_vibration_source_cached(
    omega_dot: &[f64; NUM_SPECIES],
    tv: f64,
    e_ve_cached: &[f64; NUM_SPECIES],
) -> f64 {
    let mut q = 0.0;
    for s in 0..NUM_SPECIES {
        let w = omega_dot[s];
        if w != 0.0 {
            let e_s = if e_ve_cached[s] >= 0.0 {
                e_ve_cached[s]
            } else {
                species_e_ve(s, tv)
            };
            q += w * e_s;
        }
    }
    q
}

/// Full 6-component 0-D source vector `S(U)` directly from conserved state
/// `u = [rho_N2, rho_O2, rho_NO, rho_N, rho_O, rho_ev]` and invariant `rho_e`.
#[inline]
pub fn source_vector_conserved(
    u: &[f64; 6],
    rho_e: f64,
    t_guess: f64,
    tv_guess: f64,
    cfg: &NoneqAir5Config,
) -> ([f64; 6], f64, f64) {
    let rho_s = [u[0], u[1], u[2], u[3], u[4]];
    let (tv, e_ve_sp) = invert_tv_with_species_e_ve(&rho_s, u[5], tv_guess);
    let t = invert_t(&rho_s, rho_e - u[5], t_guess);
    let omega = species_production_rates(&rho_s, t, tv, &cfg.kinetics);
    let q_tv = landau_teller_source(&rho_s, t, tv, &cfg.relaxation);
    let q_cv = chemistry_vibration_source_cached(&omega, tv, &e_ve_sp);
    (
        [
            omega[0],
            omega[1],
            omega[2],
            omega[3],
            omega[4],
            q_tv + q_cv,
        ],
        t,
        tv,
    )
}

/// Compute the 6×6 source Jacobian `J_{ij} = dS_i / dU_j` at constant `rho_e`
/// using scaled one-sided finite differences. Zero heap allocations.
#[inline]
pub fn source_jacobian_conserved(
    u: &[f64; 6],
    s0: &[f64; 6],
    rho_e: f64,
    t0: f64,
    tv0: f64,
    cfg: &NoneqAir5Config,
) -> [[f64; 6]; 6] {
    let mut jac = [[0.0; 6]; 6];
    let eps = 1.0e-7;
    let rho_tot = (u[0] + u[1] + u[2] + u[3] + u[4]).max(1e-12);

    // Precompute base (e_ve, cv_ve) at tv0 once so each perturbed column gets
    // an O(du^2) Newton-seeded tv_guess (converges in 1 eval instead of 2).
    let mut e_ve0 = [0.0_f64; NUM_SPECIES];
    let mut cv_ve0 = [0.0_f64; NUM_SPECIES];
    let mut rho_cv_ve0 = 0.0_f64;
    for s in 0..NUM_SPECIES {
        let (e_s, cv_s) = species_e_ve_and_cv_ve(s, tv0);
        e_ve0[s] = e_s;
        cv_ve0[s] = cv_s;
        if u[s] > 0.0 {
            rho_cv_ve0 += u[s] * cv_s;
        }
    }

    for j in 0..6 {
        // Skip species columns when chemistry is disabled (they have zero effect on rho_s).
        if !cfg.kinetics.enable_chemistry && j < 5 {
            continue;
        }
        let scale = if j < 5 {
            u[j].abs().max(1e-8 * rho_tot)
        } else {
            u[5].abs().max(1e-6 * rho_e.abs().max(1.0))
        };
        let du = eps * scale;
        let mut u_pert = *u;
        u_pert[j] += du;
        let tv_seed = if rho_cv_ve0 > 1e-30 {
            if j < 5 {
                (tv0 - (du * e_ve0[j]) / (rho_cv_ve0 + du * cv_ve0[j])).clamp(1.0, 1e7)
            } else {
                (tv0 + du / rho_cv_ve0).clamp(1.0, 1e7)
            }
        } else {
            tv0
        };
        let (s_pert, _, _) = source_vector_conserved(&u_pert, rho_e, t0, tv_seed, cfg);
        let inv_du = 1.0 / du;
        for i in 0..6 {
            jac[i][j] = (s_pert[i] - s0[i]) * inv_du;
        }
    }
    jac
}

/// Dimensionless Law of Mass Action relative residual
/// `|Q_r / K_c,r(T) - 1|` for each of the 5 elementary reactions at `(rho_s, T)`,
/// where `Q_r = prod_s [X_s]^{nu'' - nu'}` is the reaction quotient.
pub fn law_of_mass_action_residuals(
    rho_s: &[f64; NUM_SPECIES],
    t: f64,
    model: EquilibriumModel,
) -> [f64; NUM_REACTIONS] {
    let mut c = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        c[s] = rho_s[s].max(0.0) * INV_MOLAR_MASS[s];
    }
    let quotients = [
        (c[3] * c[3]) / c[0].max(1e-300), // N2 <-> 2N
        (c[4] * c[4]) / c[1].max(1e-300), // O2 <-> 2O
        (c[3] * c[4]) / c[2].max(1e-300), // NO <-> N + O
        (c[2] * c[3]) / (c[0] * c[4]).max(1e-300), // N2 + O <-> NO + N
        (c[1] * c[3]) / (c[2] * c[4]).max(1e-300), // NO + O <-> O2 + N
    ];
    let mut res = [0.0; NUM_REACTIONS];
    for r in 0..NUM_REACTIONS {
        let kc = equilibrium_constant_kc(r, t, model);
        res[r] = if kc > 1e-300 {
            (quotients[r] / kc - 1.0).abs()
        } else {
            quotients[r].abs()
        };
    }
    res
}
