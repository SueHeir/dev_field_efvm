//! Independent thermodynamic equilibrium solver via Helmholtz / Gibbs
//! free-energy minimization using elemental Lagrange multipliers.
//!
//! This module does **not** use any chemical-kinetic rate constants or reaction
//! mechanisms; it minimizes the ideal-gas Helmholtz free energy density
//! `F(c, T) / (R_u T) = sum_s c_s [g°_s(T)/(R_u T) + ln(c_s R_u T / p°) - 1]`
//! directly from NASA/TP-2002-211556 thermodynamic polynomials subject to
//! elemental conservation (`sum_s a_{N,s} c_s = b_N`, `sum_s a_{O,s} c_s = b_O`).
//!
//! Used as an independent thermodynamic oracle for Gate N02 (0-D reacting air
//! heat bath equilibrium verification).

use crate::thermo::{
    mixture_pressure, mixture_rho_e_total, species_g_over_rt, ELEM_N, ELEM_O, INV_MOLAR_MASS,
    MOLAR_MASS, NUM_SPECIES, P_REF_STD, R_UNIVERSAL,
};

/// Result of an independent thermodynamic equilibrium solve.
#[derive(Debug, Clone, Copy)]
pub struct EquilibriumState {
    /// Equilibrium temperature `T_eq = T_v,eq` [K].
    pub t_eq: f64,
    /// Equilibrium pressure `p_eq` [Pa].
    pub p_eq: f64,
    /// Equilibrium species partial densities `[rho_N2, rho_O2, rho_NO, rho_N, rho_O]` [kg/m³].
    pub rho_s: [f64; NUM_SPECIES],
    /// Equilibrium species mass fractions `Y_s = rho_s / rho`.
    pub mass_fractions: [f64; NUM_SPECIES],
    /// Equilibrium species mole fractions `X_s = c_s / sum c`.
    pub mole_fractions: [f64; NUM_SPECIES],
    /// Relative elemental conservation residual `max(|Delta b_N|/b_N, |Delta b_O|/b_O)`.
    pub elem_residual: f64,
    /// Relative internal energy residual `|rho_e_eq - rho_e_target| / |rho_e_target|`
    /// (`0.0` for isothermal `(rho, T)` solves).
    pub energy_residual: f64,
}

/// Solve constant-volume, constant-temperature `(b_N, b_O, T)` chemical
/// equilibrium by minimizing the Helmholtz free energy via 2-D Newton on the
/// elemental chemical potentials `(lambda_N, lambda_O)`.
///
/// `b_n` and `b_o` are elemental molar densities [mol/m³].
pub fn solve_isothermal_equilibrium(b_n: f64, b_o: f64, t: f64) -> EquilibriumState {
    let t_safe = t.max(200.0);
    let c_std = P_REF_STD / (R_UNIVERSAL * t_safe); // [mol/m^3]
    let ln_c_std = c_std.ln();

    let mut mu0 = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        mu0[s] = species_g_over_rt(s, t_safe);
    }

    // Initial guess from atomic limit: c_N ~ b_N, c_O ~ b_O
    // => lambda_N ~ mu0[N] + ln(b_N / c_std), lambda_O ~ mu0[O] + ln(b_O / c_std)
    let mut lam_n = mu0[3] + (b_n.max(1e-30) / c_std).ln();
    let mut lam_o = mu0[4] + (b_o.max(1e-30) / c_std).ln();

    // Also test diatomic limit guess (better at low T where N2, O2 dominate)
    // and pick whichever gives smaller initial log-residual.
    let lam_n_diat = 0.5 * (mu0[0] + (0.5 * b_n.max(1e-30) / c_std).ln());
    let lam_o_diat = 0.5 * (mu0[1] + (0.5 * b_o.max(1e-30) / c_std).ln());
    if lam_n_diat < lam_n {
        lam_n = lam_n_diat;
    }
    if lam_o_diat < lam_o {
        lam_o = lam_o_diat;
    }

    let eval_c = |ln_v: f64, lo_v: f64| -> [f64; NUM_SPECIES] {
        let mut c = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            let arg = (ln_c_std + ELEM_N[s] * ln_v + ELEM_O[s] * lo_v - mu0[s]).clamp(-700.0, 700.0);
            c[s] = arg.exp();
        }
        c
    };

    // Minimize convex dual potential:
    // Phi(lam_N, lam_O) = sum_s c_s(lam) - b_N * lam_N - b_O * lam_O
    // Gradient: g_N = sum_s a_{N,s} c_s - b_N, g_O = sum_s a_{O,s} c_s - b_O.
    // Hessian H is 2x2 symmetric positive definite!
    let eval_phi = |ln_v: f64, lo_v: f64| -> f64 {
        let c = eval_c(ln_v, lo_v);
        (c[0] + c[1] + c[2] + c[3] + c[4]) - b_n * ln_v - b_o * lo_v
    };

    for _ in 0..120 {
        let c = eval_c(lam_n, lam_o);
        let mut g_n = -b_n;
        let mut g_o = -b_o;
        let mut h_nn = 0.0;
        let mut h_no = 0.0;
        let mut h_oo = 0.0;
        for s in 0..NUM_SPECIES {
            g_n += ELEM_N[s] * c[s];
            g_o += ELEM_O[s] * c[s];
            h_nn += ELEM_N[s] * ELEM_N[s] * c[s];
            h_no += ELEM_N[s] * ELEM_O[s] * c[s];
            h_oo += ELEM_O[s] * ELEM_O[s] * c[s];
        }

        let res_n = if b_n > 0.0 { g_n.abs() / b_n } else { g_n.abs() };
        let res_o = if b_o > 0.0 { g_o.abs() / b_o } else { g_o.abs() };
        if res_n.max(res_o) < 1e-14 {
            break;
        }

        // Solve 2x2 SPD system H * [d_n, d_o]^T = -[g_n, g_o]^T
        // Handle degenerate single-element case cleanly.
        let (d_n, d_o) = if b_n <= 0.0 {
            (0.0, -g_o / h_oo.max(1e-300))
        } else if b_o <= 0.0 {
            (-g_n / h_nn.max(1e-300), 0.0)
        } else {
            let det = h_nn * h_oo - h_no * h_no;
            if det.abs() < 1e-300 {
                (-g_n / h_nn.max(1e-300), -g_o / h_oo.max(1e-300))
            } else {
                let dn = -(h_oo * g_n - h_no * g_o) / det;
                let do_ = -(-h_no * g_n + h_nn * g_o) / det;
                (dn, do_)
            }
        };

        // Clamp max step in log-space so exp() never overflows, then backtrack on convex Phi.
        let max_step = d_n.abs().max(d_o.abs());
        let mut alpha = if max_step > 5.0 { 5.0 / max_step } else { 1.0 };
        let phi0 = eval_phi(lam_n, lam_o);
        let dir_deriv = g_n * d_n + g_o * d_o;
        for _ in 0..30 {
            let cand_n = lam_n + alpha * d_n;
            let cand_o = lam_o + alpha * d_o;
            let phi1 = eval_phi(cand_n, cand_o);
            if phi1.is_finite() && phi1 <= phi0 + 1e-4 * alpha * dir_deriv {
                lam_n = cand_n;
                lam_o = cand_o;
                break;
            }
            alpha *= 0.5;
        }
    }

    let c = eval_c(lam_n, lam_o);
    let mut rho_s = [0.0; NUM_SPECIES];
    let mut rho_tot = 0.0;
    let mut c_tot = 0.0;
    let mut bn_out = 0.0;
    let mut bo_out = 0.0;
    for s in 0..NUM_SPECIES {
        rho_s[s] = c[s] * MOLAR_MASS[s];
        rho_tot += rho_s[s];
        c_tot += c[s];
        bn_out += ELEM_N[s] * c[s];
        bo_out += ELEM_O[s] * c[s];
    }

    let mut mass_fractions = [0.0; NUM_SPECIES];
    let mut mole_fractions = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        mass_fractions[s] = rho_s[s] / rho_tot.max(1e-300);
        mole_fractions[s] = c[s] / c_tot.max(1e-300);
    }

    let res_n = if b_n > 0.0 {
        (bn_out - b_n).abs() / b_n
    } else {
        bn_out.abs()
    };
    let res_o = if b_o > 0.0 {
        (bo_out - b_o).abs() / b_o
    } else {
        bo_out.abs()
    };

    EquilibriumState {
        t_eq: t_safe,
        p_eq: mixture_pressure(&rho_s, t_safe),
        rho_s,
        mass_fractions,
        mole_fractions,
        elem_residual: res_n.max(res_o),
        energy_residual: 0.0,
    }
}

/// Solve constant-volume, constant-internal-energy `(rho_s_init, rho_e_target)`
/// adiabatic chemical and thermal equilibrium via outer safeguarded secant /
/// bisection on `T` calling [`solve_isothermal_equilibrium`].
pub fn solve_adiabatic_equilibrium(
    rho_s_init: &[f64; NUM_SPECIES],
    rho_e_target: f64,
    t_guess: f64,
) -> EquilibriumState {
    let mut b_n = 0.0;
    let mut b_o = 0.0;
    for s in 0..NUM_SPECIES {
        let c_s = rho_s_init[s].max(0.0) * INV_MOLAR_MASS[s];
        b_n += ELEM_N[s] * c_s;
        b_o += ELEM_O[s] * c_s;
    }

    let eval_err = |t: f64| -> (f64, EquilibriumState) {
        let st = solve_isothermal_equilibrium(b_n, b_o, t);
        let e = mixture_rho_e_total(&st.rho_s, t, t);
        (e - rho_e_target, st)
    };

    let mut t_lo = 250.0_f64;
    let mut t_hi = t_guess.clamp(1000.0, 19_500.0);
    let (mut f_lo, _) = eval_err(t_lo);
    let (mut f_hi, mut st_hi) = eval_err(t_hi);

    while f_lo > 0.0 && t_lo > 50.0 {
        t_lo *= 0.5;
        f_lo = eval_err(t_lo).0;
    }
    while f_hi < 0.0 && t_hi < 25_000.0 {
        t_hi = (t_hi * 1.5).min(25_000.0);
        let (fh, sh) = eval_err(t_hi);
        f_hi = fh;
        st_hi = sh;
    }

    let scale = rho_e_target.abs().max(1.0);
    let mut best = st_hi;
    let mut t_prev = t_hi;
    let mut f_prev = f_hi;
    let mut t_cur = 0.5 * (t_lo + t_hi);

    for _ in 0..80 {
        let (f_cur, st_cur) = eval_err(t_cur);
        best = st_cur;
        best.energy_residual = f_cur.abs() / scale;
        if best.energy_residual < 1e-13 || (t_hi - t_lo) <= 1e-12 * t_cur.max(1.0) {
            break;
        }
        if f_cur < 0.0 {
            t_lo = t_cur;
            f_lo = f_cur;
        } else {
            t_hi = t_cur;
            f_hi = f_cur;
        }
        // Secant step safeguarded inside (t_lo, t_hi)
        let denom = f_cur - f_prev;
        let t_sec = if denom.abs() > 1e-30 {
            t_cur - f_cur * (t_cur - t_prev) / denom
        } else {
            0.5 * (t_lo + t_hi)
        };
        t_prev = t_cur;
        f_prev = f_cur;
        let margin = 0.05 * (t_hi - t_lo);
        t_cur = if t_sec > t_lo + margin && t_sec < t_hi - margin {
            t_sec
        } else {
            0.5 * (t_lo + t_hi)
        };
        let _ = (f_lo, f_hi);
    }

    best
}
