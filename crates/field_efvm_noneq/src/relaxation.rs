//! Landau–Teller vibrational-translational (`V-T`) relaxation with the
//! Millikan–White (1963) correlation and Park (1993) high-temperature
//! collision-limiting correction.
//!
//! # Primary sources
//!
//! 1. **Millikan & White (1963):**
//!    R. C. Millikan and D. R. White, *Systematics of Vibrational Relaxation*,
//!    **J. Chem. Phys.** 39(12):3209–3213 (1963).
//!    - Eq. (1): harmonic mole-fraction mixture rule
//!      `1 / tau_v,s^{MW} = sum_r X_r / tau_{s,r}^{MW}`.
//!    - Eq. (2) & Table I: `p * tau_{s,r}^{MW} = exp[a_{s,r} (T^{-1/3} - b_{s,r}) - 18.42]`
//!      in `atm·s`, with `a_{s,r} = 1.16e-3 * mu_{s,r}^{1/2} * theta_{v,s}^{4/3}`
//!      and `b_{s,r} = 0.015 * mu_{s,r}^{1/4}` (`mu_{s,r}` in g/mol).
//! 2. **Park (1993):**
//!    C. Park, *Review of Chemical-Kinetic Problems of Future NASA Missions,
//!    I: Earth Entries*, **J. Thermophys. Heat Transfer** 7(3):385–398 (1993).
//!    - High-temperature collision-limiting time
//!      `tau_v,s^{Park} = 1 / (sigma_v,s(T) * c_bar_s * n)`,
//!      `sigma_v,s(T) = sigma_v,s' * (50_000 / T)^2`,
//!      `sigma_v,s' = 3.0e-21 m^2` (`3.0e-17 cm^2`) for `N2, O2, NO`.
//!    - Table 2 empirical Millikan–White overrides for `NO-M` (`a = 49.5`,
//!      `b = 0.0420`) where the general MW correlation overpredicts `NO`
//!      relaxation times.
//! 3. **Gnoffo, Gupta & Shinn (1989):**
//!    **NASA TP-2867**, Eqs. (55)–(58) (Park high-T blending
//!    `tau_v,s = tau_v,s^{MW} + tau_v,s^{Park}`, with `sigma_v = 10^{-20} m^2`
//!    in the original 1989 formulation).

use core::f64::consts::PI;

use crate::thermo::{
    species_ev, tv_from_single_species_ev, AVOGADRO, INV_MOLAR_MASS, MOLAR_MASS, NUM_DIATOMICS,
    NUM_SPECIES, P_ATM, R_UNIVERSAL, THETA_V,
};

/// High-temperature collision-limiting correction added to the Millikan–White
/// vibrational relaxation time (`tau_v,s = tau_v,s^{MW} + tau_v,s^{Park}`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParkHighTCorrection {
    /// Park (1993), Table 2: `sigma_v,s(T) = sigma_v' * (50_000 / T)^2`
    /// with `sigma_v' = 3.0e-21 m^2` (`3.0e-17 cm^2`) for `N2, O2, NO`.
    Park1993,
    /// Gnoffo, Gupta & Shinn (1989), NASA TP-2867 Eq. (56): constant
    /// `sigma_v = 1.0e-20 m^2` (`1.0e-16 cm^2`).
    Gnoffo1989Constant,
    /// Pure Millikan & White (1963) with no high-temperature correction.
    None,
}

/// Configuration for Millikan–White + Park V-T relaxation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RelaxationConfig {
    /// High-temperature collision-limiting model (default: `Park1993`).
    pub high_t_correction: ParkHighTCorrection,
    /// Apply Park (1993) Table 2 override (`a = 49.5, b = 0.0420`) for `NO-M`
    /// collisions (default: `true`).
    pub use_park1993_no_override: bool,
}

impl Default for RelaxationConfig {
    fn default() -> Self {
        Self {
            high_t_correction: ParkHighTCorrection::Park1993,
            use_park1993_no_override: true,
        }
    }
}

/// Millikan–White parameters `(a_{s,r}, b_{s,r})` for oscillator `s < 3`
/// colliding with partner `r < 5`.
#[inline]
pub fn millikan_white_ab(s: usize, r: usize, use_park1993_no_override: bool) -> (f64, f64) {
    debug_assert!(s < NUM_DIATOMICS && r < NUM_SPECIES);
    if use_park1993_no_override && s == 2 {
        // Park (1993) Table 2 override for NO-M collisions.
        return (49.5, 0.0420);
    }
    let m_s_g = MOLAR_MASS[s] * 1000.0;
    let m_r_g = MOLAR_MASS[r] * 1000.0;
    let mu = (m_s_g * m_r_g) / (m_s_g + m_r_g); // reduced molar mass [g/mol]
    let a = 1.16e-3 * mu.sqrt() * THETA_V[s].powf(4.0 / 3.0);
    let b = 0.015 * mu.powf(0.25);
    (a, b)
}

/// Binary Millikan–White relaxation time `tau_{s,r}^{MW}` [s] for diatomic `s`
/// colliding with partner `r` at temperature `t` [K] and pressure `p` [Pa].
#[inline]
pub fn tau_mw_pair(s: usize, r: usize, t: f64, p: f64, use_park1993_no_override: bool) -> f64 {
    let (a, b) = millikan_white_ab(s, r, use_park1993_no_override);
    let t_safe = t.max(50.0);
    let p_atm = (p / P_ATM).max(1e-30);
    let exponent = (a * (t_safe.powf(-1.0 / 3.0) - b) - 18.42).clamp(-700.0, 700.0);
    exponent.exp() / p_atm
}

/// Park (1993) / Gnoffo (1989) high-temperature collision-limiting relaxation
/// time `tau_v,s^{Park}` [s] for diatomic `s < 3`.
#[inline]
pub fn tau_park_collision_limit(
    s: usize,
    t: f64,
    total_number_density: f64,
    mode: ParkHighTCorrection,
) -> f64 {
    let t_safe = t.max(50.0);
    let sigma_v = match mode {
        ParkHighTCorrection::Park1993 => {
            let ratio = 50_000.0 / t_safe;
            3.0e-21 * ratio * ratio
        }
        ParkHighTCorrection::Gnoffo1989Constant => 1.0e-20,
        ParkHighTCorrection::None => return 0.0,
    };
    let c_bar = (8.0 * R_UNIVERSAL * t_safe / (PI * MOLAR_MASS[s])).sqrt();
    1.0 / (sigma_v * c_bar * total_number_density.max(1e-30))
}

/// Compute mixture vibrational relaxation times `[tau_N2, tau_O2, tau_NO]` [s]
/// at translational temperature `t` [K] and species densities `rho_s` [kg/m³].
#[inline]
pub fn vibrational_relaxation_times(
    rho_s: &[f64; NUM_SPECIES],
    t: f64,
    cfg: &RelaxationConfig,
) -> [f64; NUM_DIATOMICS] {
    let mut c_s = [0.0; NUM_SPECIES];
    let mut c_tot = 0.0;
    for r in 0..NUM_SPECIES {
        let cr = rho_s[r].max(0.0) * INV_MOLAR_MASS[r];
        c_s[r] = cr;
        c_tot += cr;
    }
    if c_tot <= 1e-30 {
        return [1.0e30; NUM_DIATOMICS];
    }
    let inv_c_tot = 1.0 / c_tot;
    let p = c_tot * R_UNIVERSAL * t.max(50.0);
    let n_tot = c_tot * AVOGADRO;

    let mut tau = [0.0; NUM_DIATOMICS];
    for s in 0..NUM_DIATOMICS {
        let mut inv_tau_mw = 0.0;
        for r in 0..NUM_SPECIES {
            let x_r = c_s[r] * inv_c_tot;
            if x_r > 0.0 {
                let t_sr = tau_mw_pair(s, r, t, p, cfg.use_park1993_no_override);
                inv_tau_mw += x_r / t_sr;
            }
        }
        let tau_mw = if inv_tau_mw > 0.0 {
            1.0 / inv_tau_mw
        } else {
            1.0e30
        };
        let tau_p = tau_park_collision_limit(s, t, n_tot, cfg.high_t_correction);
        tau[s] = tau_mw + tau_p;
    }
    tau
}

/// Landau–Teller translational-vibrational energy exchange source term
/// `Q_{T-v} = sum_{s < 3} rho_s * (e_v,s(T) - e_v,s(T_v)) / tau_v,s` [W/m³].
#[inline]
pub fn landau_teller_source(
    rho_s: &[f64; NUM_SPECIES],
    t: f64,
    tv: f64,
    cfg: &RelaxationConfig,
) -> f64 {
    let tau = vibrational_relaxation_times(rho_s, t, cfg);
    let mut q_tv = 0.0;
    for s in 0..NUM_DIATOMICS {
        if rho_s[s] > 0.0 {
            let ev_eq = species_ev(s, t);
            let ev_cur = species_ev(s, tv);
            q_tv += rho_s[s] * (ev_eq - ev_cur) / tau[s];
        }
    }
    q_tv
}

/// Exact analytic solution of the isothermal Landau–Teller relaxation ODE
/// `de_v/dt = (e_v^*(T) - e_v) / tau_v(T, p)` for a single pure diatomic species
/// `s ∈ {0: N2, 1: O2, 2: NO}` at constant `(T, p)`.
///
/// Returns `(e_v(t), T_v(t), tau_v)`.
#[inline]
pub fn isothermal_landau_teller_exact(
    s: usize,
    t_bath: f64,
    p_bath: f64,
    tv_0: f64,
    time: f64,
    cfg: &RelaxationConfig,
) -> (f64, f64, f64) {
    debug_assert!(s < NUM_DIATOMICS);
    let mut rho_s = [0.0; NUM_SPECIES];
    rho_s[s] = p_bath * MOLAR_MASS[s] / (R_UNIVERSAL * t_bath);
    let tau_v = vibrational_relaxation_times(&rho_s, t_bath, cfg)[s];
    let ev_eq = species_ev(s, t_bath);
    let ev_0 = species_ev(s, tv_0);
    let ev_t = ev_eq + (ev_0 - ev_eq) * (-time / tau_v).exp();
    let tv_t = tv_from_single_species_ev(s, ev_t);
    (ev_t, tv_t, tau_v)
}
