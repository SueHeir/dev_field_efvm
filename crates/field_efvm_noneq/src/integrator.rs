//! Stiff 0-D thermochemical nonequilibrium ODE integrators for
//! `dU/dt = S(U)`, where `U = [rho_N2, rho_O2, rho_NO, rho_N, rho_O, rho_ev]`
//! at constant total internal energy density `rho_e`.
//!
//! All solvers are allocation-free (stack-allocated `6` and `6×6` arrays),
//! preserve all linear invariants (total mass, elemental N, elemental O, total
//! energy `rho_e`) to machine round-off, and support both fixed-step
//! convergence studies and positivity-preserving adaptive time stepping.
//!
//! # Integrators
//!
//! - [`IntegratorKind::PointImplicitEuler`]: 1st-order L-stable linearly
//!   implicit Euler `(I - dt J) dU = dt S(U^n)` (Gnoffo 1989; Candler &
//!   MacCormack 1991).
//! - [`IntegratorKind::Rosenbrock2`]: 2nd-order L-stable ROS2 W-method
//!   (Verwer, Spee, Blom & Hundsdorfer 1999, `gamma = 1 - 1/sqrt(2)`), single
//!   6×6 LU factorization per step with a free embedded 1st-order error
//!   estimate.
//! - [`IntegratorKind::Sdirk2`]: 2nd-order L-stable 2-stage Alexander SDIRK2
//!   (`gamma = 1 - 1/sqrt(2)`) with Newton iterations.

use crate::kinetics::{
    source_jacobian_conserved, source_vector_conserved, NoneqAir5Config,
};
use crate::relaxation::{vibrational_relaxation_times, RelaxationConfig};
use crate::thermo::{
    invert_t, invert_tv, mixture_density, mixture_pressure, mixture_rho_e_total, mixture_rho_ev,
    species_ev, NUM_SPECIES,
};

/// L-stable parameter `gamma = 1 - 1 / sqrt(2)` for ROS2 and Alexander SDIRK2.
const GAMMA_L2: f64 = 1.0 - core::f64::consts::FRAC_1_SQRT_2;

/// Stiff 0-D ODE time-integration scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegratorKind {
    /// 1st-order L-stable linearly implicit (point-implicit) Euler.
    PointImplicitEuler,
    /// 2nd-order L-stable ROS2 Rosenbrock W-method (recommended default).
    Rosenbrock2,
    /// 2nd-order L-stable 2-stage Alexander SDIRK2 with Newton iterations.
    Sdirk2,
}

/// Complete 0-D thermochemical nonequilibrium heat-bath state.
#[derive(Debug, Clone, Copy)]
pub struct BathState {
    /// Species partial densities `[rho_N2, rho_O2, rho_NO, rho_N, rho_O]` [kg/m³].
    pub rho_s: [f64; NUM_SPECIES],
    /// Mixture vibrational energy density `rho e_v` [J/m³].
    pub rho_ev: f64,
    /// Invariant total internal energy density `rho e = rho e_tr(T) + rho e_v(T_v)` [J/m³].
    pub rho_e: f64,
    /// Translational-rotational temperature `T` [K].
    pub t: f64,
    /// Vibrational temperature `T_v` [K].
    pub tv: f64,
    /// Static pressure `p = sum_s rho_s R_s T` [Pa].
    pub p: f64,
}

impl BathState {
    /// Construct a 0-D heat-bath state from species densities `[N2, O2, NO, N, O]`
    /// [kg/m³], translational temperature `t` [K], and vibrational temperature `tv` [K].
    pub fn from_rho_t_tv(rho_s: [f64; NUM_SPECIES], t: f64, tv: f64) -> Self {
        let rho_ev = mixture_rho_ev(&rho_s, tv);
        let rho_e = mixture_rho_e_total(&rho_s, t, tv);
        let p = mixture_pressure(&rho_s, t);
        Self {
            rho_s,
            rho_ev,
            rho_e,
            t,
            tv,
            p,
        }
    }

    /// Construct a 0-D heat-bath state from total pressure `p` [Pa], mole fractions
    /// `x_s` (normalized automatically), translational temperature `t` [K], and
    /// vibrational temperature `tv` [K].
    pub fn from_p_mole_fractions_t_tv(
        p: f64,
        x_s: [f64; NUM_SPECIES],
        t: f64,
        tv: f64,
    ) -> Self {
        let sum_x: f64 = x_s.iter().sum();
        let inv_sum = 1.0 / sum_x.max(1e-30);
        let c_tot = p / (crate::thermo::R_UNIVERSAL * t);
        let mut rho_s = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            rho_s[s] = (x_s[s] * inv_sum) * c_tot * crate::thermo::MOLAR_MASS[s];
        }
        Self::from_rho_t_tv(rho_s, t, tv)
    }

    /// Total mixture density `rho = sum_s rho_s` [kg/m³].
    #[inline]
    pub fn density(&self) -> f64 {
        mixture_density(&self.rho_s)
    }

    /// Re-decode `(t, tv, p)` from `(rho_s, rho_ev, rho_e)`.
    #[inline]
    pub fn sync_temperatures(&mut self) {
        self.tv = invert_tv(&self.rho_s, self.rho_ev, self.tv);
        self.t = invert_t(&self.rho_s, self.rho_e - self.rho_ev, self.t);
        self.p = mixture_pressure(&self.rho_s, self.t);
    }

    #[inline]
    pub fn to_conserved(&self) -> [f64; 6] {
        [
            self.rho_s[0],
            self.rho_s[1],
            self.rho_s[2],
            self.rho_s[3],
            self.rho_s[4],
            self.rho_ev,
        ]
    }

    #[inline]
    pub fn set_conserved(&mut self, u: [f64; 6]) {
        self.rho_s = [u[0], u[1], u[2], u[3], u[4]];
        self.rho_ev = u[5];
        self.sync_temperatures();
    }
}

/// Statistics returned by [`advance_adaptive`].
#[derive(Debug, Clone, Copy, Default)]
pub struct AdvanceStats {
    /// Whether the requested interval was covered within the adaptive time tolerance.
    pub finished: bool,
    /// Time covered by accepted substeps [s].
    pub elapsed: f64,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
    pub min_dt_used: f64,
    pub max_dt_used: f64,
}

/// Failure reason for a single fixed step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepError {
    SingularJacobian,
    NegativeState,
    NonFiniteState,
    NewtonDidNotConverge,
}

/// In-place 6×6 LU factorization with partial pivoting.
/// Returns `Some(piv)` on success, `None` if singular.
#[inline]
fn lu_factor_6x6(a: &mut [[f64; 6]; 6]) -> Option<[usize; 6]> {
    let mut piv = [0, 1, 2, 3, 4, 5];
    for k in 0..6 {
        let mut max_row = k;
        let mut max_val = a[k][k].abs();
        for i in (k + 1)..6 {
            let v = a[i][k].abs();
            if v > max_val {
                max_val = v;
                max_row = i;
            }
        }
        if !max_val.is_finite() || max_val < 1e-300 {
            return None;
        }
        if max_row != k {
            a.swap(k, max_row);
            piv.swap(k, max_row);
        }
        let inv_diag = 1.0 / a[k][k];
        for i in (k + 1)..6 {
            let factor = a[i][k] * inv_diag;
            a[i][k] = factor;
            for j in (k + 1)..6 {
                a[i][j] -= factor * a[k][j];
            }
        }
    }
    Some(piv)
}

/// Solve `A x = b` using an LU factorization produced by [`lu_factor_6x6`].
#[inline]
fn lu_solve_6x6(lu: &[[f64; 6]; 6], piv: &[usize; 6], b: &[f64; 6]) -> [f64; 6] {
    let mut x = [0.0; 6];
    for i in 0..6 {
        x[i] = b[piv[i]];
    }
    for i in 1..6 {
        let mut sum = x[i];
        for j in 0..i {
            sum -= lu[i][j] * x[j];
        }
        x[i] = sum;
    }
    for i in (0..6).rev() {
        let mut sum = x[i];
        for j in (i + 1)..6 {
            sum -= lu[i][j] * x[j];
        }
        x[i] = sum / lu[i][i];
    }
    x
}

/// Build `M = I - coeff * J`.
#[inline]
fn build_lhs_6x6(jac: &[[f64; 6]; 6], coeff: f64) -> [[f64; 6]; 6] {
    let mut m = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            m[i][j] = -coeff * jac[i][j];
        }
        m[i][i] += 1.0;
    }
    m
}

/// Check strict non-negativity and finiteness of conserved state `u`.
/// Small negative numerical noise (`>= -1e-15 * rho_tot` for trace species that
/// are essentially zero) is NOT silently clamped during fixed-step checks if
/// `strict_positivity` is true; instead we require `u[i] >= 0.0` (or
/// `u[i] >= -1e-16 * rho_tot` only for round-off when a species is zero).
#[inline]
fn check_state_valid(u: &[f64; 6], rho_tot: f64) -> Result<(), StepError> {
    for &v in u.iter() {
        if !v.is_finite() {
            return Err(StepError::NonFiniteState);
        }
    }
    // Allow tiny negative round-off only below machine epsilon of rho_tot;
    // any genuine negative density triggers step rejection.
    let neg_floor = -1e-15 * rho_tot;
    for s in 0..NUM_SPECIES {
        if u[s] < neg_floor {
            return Err(StepError::NegativeState);
        }
    }
    if u[5] < -1e-12 {
        return Err(StepError::NegativeState);
    }
    Ok(())
}

/// Perform one fixed-step update of `state` by `dt` using `kind`.
/// Returns `(embedded_err_norm)` on success (`0.0` for `PointImplicitEuler` and `Sdirk2`).
pub fn step_fixed(
    state: &mut BathState,
    dt: f64,
    cfg: &NoneqAir5Config,
    kind: IntegratorKind,
) -> Result<f64, StepError> {
    let u0 = state.to_conserved();
    let rho_tot = state.density().max(1e-30);
    let (s0, t0, tv0) = source_vector_conserved(&u0, state.rho_e, state.t, state.tv, cfg);
    let jac = source_jacobian_conserved(&u0, &s0, state.rho_e, t0, tv0, cfg);

    match kind {
        IntegratorKind::PointImplicitEuler => {
            let mut lhs = build_lhs_6x6(&jac, dt);
            let piv = lu_factor_6x6(&mut lhs).ok_or(StepError::SingularJacobian)?;
            let mut rhs = [0.0; 6];
            for i in 0..6 {
                rhs[i] = dt * s0[i];
            }
            let du = lu_solve_6x6(&lhs, &piv, &rhs);
            let mut u1 = [0.0; 6];
            for i in 0..6 {
                u1[i] = u0[i] + du[i];
            }
            check_state_valid(&u1, rho_tot)?;
            for s in 0..NUM_SPECIES {
                if u1[s] < 0.0 {
                    u1[s] = 0.0;
                }
            }
            if u1[5] < 0.0 {
                u1[5] = 0.0;
            }
            state.set_conserved(u1);
            Ok(0.0)
        }
        IntegratorKind::Rosenbrock2 => {
            let mut lhs = build_lhs_6x6(&jac, GAMMA_L2 * dt);
            let piv = lu_factor_6x6(&mut lhs).ok_or(StepError::SingularJacobian)?;
            let k1 = lu_solve_6x6(&lhs, &piv, &s0);

            let mut u_stage = [0.0; 6];
            for i in 0..6 {
                u_stage[i] = u0[i] + dt * k1[i];
            }
            check_state_valid(&u_stage, rho_tot)?;
            for s in 0..NUM_SPECIES {
                if u_stage[s] < 0.0 {
                    u_stage[s] = 0.0;
                }
            }
            if u_stage[5] < 0.0 {
                u_stage[5] = 0.0;
            }

            let (s1, _, _) = source_vector_conserved(&u_stage, state.rho_e, t0, tv0, cfg);
            let mut rhs2 = [0.0; 6];
            for i in 0..6 {
                rhs2[i] = s1[i] - 2.0 * k1[i];
            }
            let k2 = lu_solve_6x6(&lhs, &piv, &rhs2);

            let mut u1 = [0.0; 6];
            let mut err_sq = 0.0;
            let ev_scale = state.rho_e.abs().max(1.0);
            for i in 0..6 {
                u1[i] = u0[i] + dt * (1.5 * k1[i] + 0.5 * k2[i]);
                // Embedded 1st-order estimate: u_low = u0 + dt * k1 => err = 0.5 * dt * (k1 + k2)
                let e_i = 0.5 * dt * (k1[i] + k2[i]);
                let sc = if i < 5 {
                    u0[i].abs().max(u1[i].abs()).max(1e-6 * rho_tot)
                } else {
                    u0[5].abs().max(u1[5].abs()).max(1e-6 * ev_scale)
                };
                let r = e_i / sc;
                err_sq += r * r;
            }
            check_state_valid(&u1, rho_tot)?;
            for s in 0..NUM_SPECIES {
                if u1[s] < 0.0 {
                    u1[s] = 0.0;
                }
            }
            if u1[5] < 0.0 {
                u1[5] = 0.0;
            }
            state.set_conserved(u1);
            Ok((err_sq / 6.0).sqrt())
        }
        IntegratorKind::Sdirk2 => {
            // Stage 1: u1 = u0 + gamma * dt * S(u1)
            let mut lhs = build_lhs_6x6(&jac, GAMMA_L2 * dt);
            let piv = lu_factor_6x6(&mut lhs).ok_or(StepError::SingularJacobian)?;

            let mut u_s1 = u0;
            let mut s_s1 = s0;
            for iter in 0..12 {
                let mut res = [0.0; 6];
                for i in 0..6 {
                    res[i] = -(u_s1[i] - u0[i] - GAMMA_L2 * dt * s_s1[i]);
                }
                let du = lu_solve_6x6(&lhs, &piv, &res);
                let mut max_rel = 0.0_f64;
                for i in 0..6 {
                    u_s1[i] += du[i];
                    let sc = if i < 5 {
                        rho_tot
                    } else {
                        state.rho_e.abs().max(1.0)
                    };
                    max_rel = max_rel.max(du[i].abs() / sc);
                }
                check_state_valid(&u_s1, rho_tot)?;
                let (sn, _, _) = source_vector_conserved(&u_s1, state.rho_e, t0, tv0, cfg);
                s_s1 = sn;
                if max_rel < 1e-12 {
                    break;
                }
                if iter == 11 {
                    return Err(StepError::NewtonDidNotConverge);
                }
            }

            // Stage 2: u2 = u0 + (1 - gamma) * dt * S(u_s1) + gamma * dt * S(u2)
            let mut base = [0.0; 6];
            for i in 0..6 {
                base[i] = u0[i] + (1.0 - GAMMA_L2) * dt * s_s1[i];
            }
            let mut u_s2 = u_s1;
            let mut s_s2 = s_s1;
            for iter in 0..12 {
                let mut res = [0.0; 6];
                for i in 0..6 {
                    res[i] = -(u_s2[i] - base[i] - GAMMA_L2 * dt * s_s2[i]);
                }
                let du = lu_solve_6x6(&lhs, &piv, &res);
                let mut max_rel = 0.0_f64;
                for i in 0..6 {
                    u_s2[i] += du[i];
                    let sc = if i < 5 {
                        rho_tot
                    } else {
                        state.rho_e.abs().max(1.0)
                    };
                    max_rel = max_rel.max(du[i].abs() / sc);
                }
                check_state_valid(&u_s2, rho_tot)?;
                let (sn, _, _) = source_vector_conserved(&u_s2, state.rho_e, t0, tv0, cfg);
                s_s2 = sn;
                if max_rel < 1e-12 {
                    break;
                }
                if iter == 11 {
                    return Err(StepError::NewtonDidNotConverge);
                }
            }
            state.set_conserved(u_s2);
            Ok(0.0)
        }
    }
}

/// Advance adaptively, returning partial progress as `Ok` with `finished = false` at the step limit.
pub fn advance_adaptive(
    state: &mut BathState,
    dt_total: f64,
    cfg: &NoneqAir5Config,
    kind: IntegratorKind,
    rtol: f64,
    dt_init: f64,
    max_steps: usize,
) -> Result<AdvanceStats, StepError> {
    if dt_total <= 0.0 {
        return Ok(AdvanceStats {
            finished: true,
            ..AdvanceStats::default()
        });
    }
    let mut t_cur = 0.0;
    let mut dt = dt_init.min(dt_total).max(1e-15 * dt_total);
    let mut stats = AdvanceStats {
        min_dt_used: f64::INFINITY,
        ..AdvanceStats::default()
    };

    while t_cur < dt_total && stats.accepted_steps < max_steps {
        let rem = dt_total - t_cur;
        if rem <= 1e-15 * dt_total {
            break;
        }
        let h = dt.min(rem);
        let mut trial = *state;
        match step_fixed(&mut trial, h, cfg, kind) {
            Ok(err_norm) => {
                let accept = match kind {
                    IntegratorKind::Rosenbrock2 => err_norm <= rtol,
                    _ => true,
                };
                if accept {
                    *state = trial;
                    t_cur += h;
                    stats.accepted_steps += 1;
                    stats.min_dt_used = stats.min_dt_used.min(h);
                    stats.max_dt_used = stats.max_dt_used.max(h);
                    if kind == IntegratorKind::Rosenbrock2 {
                        let factor = if err_norm > 1e-30 {
                            (0.9 * (rtol / err_norm).sqrt()).clamp(0.2, 2.5)
                        } else {
                            2.5
                        };
                        dt = h * factor;
                    } else {
                        dt = h * 1.5;
                    }
                } else {
                    stats.rejected_steps += 1;
                    let factor = (0.9 * (rtol / err_norm).sqrt()).clamp(0.1, 0.5);
                    dt = h * factor;
                    if dt < 1e-18 * dt_total.max(1e-12) {
                        return Err(StepError::NegativeState);
                    }
                }
            }
            Err(_) => {
                stats.rejected_steps += 1;
                dt = 0.25 * h;
                if dt < 1e-18 * dt_total.max(1e-12) {
                    return Err(StepError::NegativeState);
                }
            }
        }
    }
    stats.elapsed = t_cur;
    stats.finished = dt_total - t_cur <= 1e-15 * dt_total;
    Ok(stats)
}

/// Integrate the isothermal Landau–Teller ODE `de_v/dt = (e_v^*(T) - e_v)/tau_v`
/// for pure diatomic species `s ∈ {0: N2, 1: O2, 2: NO}` over `n_steps` uniform
/// steps of size `dt = t_end / n_steps` using `kind`.
///
/// Used directly by Gate N01a to verify exact convergence to the closed-form
/// Landau–Teller exponential solution.
#[allow(clippy::too_many_arguments)]
pub fn integrate_isothermal_landau_teller(
    s: usize,
    t_bath: f64,
    p_bath: f64,
    tv_0: f64,
    t_end: f64,
    n_steps: usize,
    rel_cfg: &RelaxationConfig,
    kind: IntegratorKind,
) -> (f64, f64) {
    let mut rho_s = [0.0; NUM_SPECIES];
    rho_s[s] = p_bath * crate::thermo::MOLAR_MASS[s] / (crate::thermo::R_UNIVERSAL * t_bath);
    let tau_v = vibrational_relaxation_times(&rho_s, t_bath, rel_cfg)[s];
    let ev_eq = species_ev(s, t_bath);
    let mut ev = species_ev(s, tv_0);
    let dt = t_end / (n_steps as f64);
    let a = dt / tau_v; // dimensionless stiffness parameter

    match kind {
        IntegratorKind::PointImplicitEuler => {
            // (1 + a) ev^{n+1} = ev^n + a * ev_eq
            let inv = 1.0 / (1.0 + a);
            for _ in 0..n_steps {
                ev = (ev + a * ev_eq) * inv;
            }
        }
        IntegratorKind::Rosenbrock2 => {
            // Exact scalar ROS2 applied to linear ODE de_v/dt = -(ev - ev_eq)/tau_v:
            // J = -1/tau_v, (1 + gamma*a) k1 = (ev_eq - ev)/tau_v
            // (1 + gamma*a) k2 = (ev_eq - (ev + dt*k1))/tau_v - 2*k1
            // ev^{n+1} = ev + dt*(1.5*k1 + 0.5*k2)
            let inv_lhs = 1.0 / (1.0 + GAMMA_L2 * a);
            let inv_tau = 1.0 / tau_v;
            for _ in 0..n_steps {
                let k1 = (ev_eq - ev) * inv_tau * inv_lhs;
                let k2 = ((ev_eq - (ev + dt * k1)) * inv_tau - 2.0 * k1) * inv_lhs;
                ev += dt * (1.5 * k1 + 0.5 * k2);
            }
        }
        IntegratorKind::Sdirk2 => {
            // Exact scalar Alexander SDIRK2 on linear ODE
            let inv_lhs = 1.0 / (1.0 + GAMMA_L2 * a);
            let inv_tau = 1.0 / tau_v;
            for _ in 0..n_steps {
                let ev_1 = (ev + GAMMA_L2 * a * ev_eq) * inv_lhs;
                let s_1 = (ev_eq - ev_1) * inv_tau;
                let base = ev + (1.0 - GAMMA_L2) * dt * s_1;
                ev = (base + GAMMA_L2 * a * ev_eq) * inv_lhs;
            }
        }
    }

    let tv = crate::thermo::tv_from_single_species_ev(s, ev);
    (ev, tv)
}

#[cfg(test)]
mod fallback_tests {
    use super::*;
    use crate::soa::NoneqAir5Soa;

    #[test]
    fn step_limit_returns_partial_success_and_continues_soa() {
        let cfg = NoneqAir5Config::default();
        let kind = IntegratorKind::PointImplicitEuler;
        let initial = BathState::from_rho_t_tv([0.79, 0.21, 0.0, 0.0, 0.0], 6000.0, 1000.0);
        let mut bath = initial;
        let stats = advance_adaptive(&mut bath, 1.0, &cfg, kind, 1e-4, 1e-12, 3).unwrap();
        assert_eq!(stats.accepted_steps, 3);
        assert_eq!(stats.rejected_steps, 0);
        let mut soa = NoneqAir5Soa::from_uniform(2, initial);
        assert_eq!(soa.advance_adaptive_soa(1.0, &cfg, kind, 1e-4, 1e-12, 3), Ok(6));
        assert_ne!(bath.t, initial.t);
        assert_eq!(soa.get_cell(1).t.to_bits(), bath.t.to_bits());
        assert!(!stats.finished);
        assert_eq!(stats.elapsed, 1e-12 + 1.5e-12 + 1.5e-12 * 1.5);
        let full = advance_adaptive(&mut bath, 1e-12, &cfg, kind, 1e-4, 1e-12, 1).unwrap();
        assert!(full.finished);
    }
}
