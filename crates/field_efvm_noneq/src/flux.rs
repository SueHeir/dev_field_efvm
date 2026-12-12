//! Multi-species two-temperature inviscid numerical flux functions for
//! 2-D axisymmetric Euler equations (`AUSM+-up`, `HLLC`, `Rusanov`).
//!
//! All three fluxes:
//! - Operate directly in the face-normal frame `(nz, nr)` for arbitrary
//!   curvilinear body-fitted axisymmetric quadrilateral meshes.
//! - Satisfy exact species-mass consistency `sum_s F_{rho_s} == F_rho` to
//!   machine round-off.
//! - Reduce identically to the physical Euler flux on uniform states
//!   `F(U, U, n) == F_phys(U, n)`.
//! - Preserve species positivity under standard CFL bounds.
//!
//! # Primary Sources
//! - **AUSM+-up:** M.-S. Liou, *A sequel to AUSM, Part II: AUSM+-up for all
//!   speeds*, **J. Comput. Phys.** 214(1):137–170 (2006), Eqs. (18)–(24) and
//!   (69)–(77); multi-species advection of `(Y_s, e_v)` on the mass flux
//!   `mdot_1/2` per Liou (2006) §5.
//! - **HLLC:** E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid
//!   Dynamics*, 3rd ed. (2009), Ch. 10, extended to multi-species passive
//!   contact scalars `(Y_s, e_v)`.
//! - **Rusanov:** V. V. Rusanov (1961), local Lax–Friedrichs flux.

use crate::flow_state::{NoneqConsVar, NoneqPrimVar};
use crate::thermo::NUM_SPECIES;

/// Multi-species numerical flux scheme selection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoneqFluxKind {
    /// Liou (2006) AUSM+-up all-speed flux splitting (recommended default).
    AusmPlusUp,
    /// Multi-species contact-preserving HLLC.
    Hllc,
    /// Rusanov (local Lax–Friedrichs) positivity-preserving flux.
    Rusanov,
}

impl NoneqFluxKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::AusmPlusUp => "ausm_plus_up",
            Self::Hllc => "hllc",
            Self::Rusanov => "rusanov",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "ausm" | "ausm+" | "ausm_plus_up" | "ausm+-up" => Some(Self::AusmPlusUp),
            "hllc" => Some(Self::Hllc),
            "rusanov" | "llf" => Some(Self::Rusanov),
            _ => None,
        }
    }
}

/// Physical Euler flux dotted with unit normal `(nz, nr)`.
#[inline]
pub fn physical_flux_normal(st: &NoneqPrimVar, nz: f64, nr: f64) -> NoneqConsVar {
    let un = st.u * nz + st.v * nr;
    let mdot = st.rho * un;
    let mut rho_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        rho_s[s] = st.rho_s[s] * un;
    }
    NoneqConsVar {
        rho_s,
        rho_u: mdot * st.u + st.p * nz,
        rho_v: mdot * st.v + st.p * nr,
        rho_e_tot: mdot * st.h_tot,
        rho_ev: mdot * st.e_v,
    }
}

/// Dispatch numerical flux `F(left, right, n_hat)` per unit face area.
#[inline]
pub fn compute_face_flux(
    left: &NoneqPrimVar,
    right: &NoneqPrimVar,
    nz: f64,
    nr: f64,
    kind: NoneqFluxKind,
) -> NoneqConsVar {
    match kind {
        NoneqFluxKind::AusmPlusUp => flux_ausm_plus_up(left, right, nz, nr),
        NoneqFluxKind::Hllc => flux_hllc(left, right, nz, nr),
        NoneqFluxKind::Rusanov => flux_rusanov(left, right, nz, nr),
    }
}

// ─── AUSM+-up (Liou 2006) ────────────────────────────────────────────────────

#[inline]
fn m4_plus(m: f64, beta: f64) -> f64 {
    if m.abs() >= 1.0 {
        0.5 * (m + m.abs())
    } else {
        let mp2 = 0.25 * (m + 1.0) * (m + 1.0);
        let mm2 = -0.25 * (m - 1.0) * (m - 1.0);
        mp2 * (1.0 - 16.0 * beta * mm2)
    }
}

#[inline]
fn m4_minus(m: f64, beta: f64) -> f64 {
    if m.abs() >= 1.0 {
        0.5 * (m - m.abs())
    } else {
        let mp2 = 0.25 * (m + 1.0) * (m + 1.0);
        let mm2 = -0.25 * (m - 1.0) * (m - 1.0);
        mm2 * (1.0 + 16.0 * beta * mp2)
    }
}

#[inline]
fn p5_plus(m: f64, alpha: f64) -> f64 {
    if m.abs() >= 1.0 {
        if m > 0.0 {
            1.0
        } else {
            0.0
        }
    } else {
        let mp2 = 0.25 * (m + 1.0) * (m + 1.0);
        let mm2 = -0.25 * (m - 1.0) * (m - 1.0);
        mp2 * ((2.0 - m) - 16.0 * alpha * m * mm2)
    }
}

#[inline]
fn p5_minus(m: f64, alpha: f64) -> f64 {
    if m.abs() >= 1.0 {
        if m < 0.0 {
            1.0
        } else {
            0.0
        }
    } else {
        let mp2 = 0.25 * (m + 1.0) * (m + 1.0);
        let mm2 = -0.25 * (m - 1.0) * (m - 1.0);
        mm2 * ((-2.0 - m) + 16.0 * alpha * m * mp2)
    }
}

/// Multi-species two-temperature AUSM+-up flux (Liou 2006, Eqs. 69–77).
#[inline]
pub fn flux_ausm_plus_up(
    left: &NoneqPrimVar,
    right: &NoneqPrimVar,
    nz: f64,
    nr: f64,
) -> NoneqConsVar {
    const K_P: f64 = 0.25;
    const K_U: f64 = 0.75;
    const SIGMA: f64 = 1.0;
    const BETA: f64 = 0.125;
    // Liou (2006) Eq. (71): M_0^2 = min(1, max(M_bar^2, M_inf^2)).
    // For supersonic/hypersonic freestreams (M_inf >= 1), M_0 = 1, f_a = 1,
    // and alpha = 3/16, providing full pressure-velocity coupling p_u across
    // strong bow shocks and preventing stagnation-line carbuncle instability.
    const M_CO_SQ: f64 = 1.0;

    let un_l = left.u * nz + left.v * nr;
    let un_r = right.u * nz + right.v * nr;

    let a_f = 0.5 * (left.a_f + right.a_f);
    let inv_af = 1.0 / a_f.max(1e-12);
    let m_l = un_l * inv_af;
    let m_r = un_r * inv_af;

    let mbar_sq = 0.5 * (m_l * m_l + m_r * m_r);
    // Unlike clamp, max uses the cutoff when mbar_sq is NaN.
    let mbar_sq_floored = mbar_sq.max(M_CO_SQ);
    let m0_sq = mbar_sq_floored.min(1.0);
    let m0 = m0_sq.sqrt();
    let f_a = m0 * (2.0 - m0);
    let alpha = (3.0 / 16.0) * (-4.0 + 5.0 * f_a * f_a);

    let rho_f = 0.5 * (left.rho + right.rho);
    let m_p = -(K_P / f_a) * (1.0 - SIGMA * mbar_sq).max(0.0) * (right.p - left.p)
        / (rho_f * a_f * a_f).max(1e-30);
    let m_f = m4_plus(m_l, BETA) + m4_minus(m_r, BETA) + m_p;

    let p5_l = p5_plus(m_l, alpha);
    let p5_r = p5_minus(m_r, alpha);
    let p_u = -K_U * p5_l * p5_r * (left.rho + right.rho) * (f_a * a_f) * (un_r - un_l);
    let p_f = p5_l * left.p + p5_r * right.p + p_u;

    let (mdot, up) = if m_f >= 0.0 {
        (a_f * m_f * left.rho, left)
    } else {
        (a_f * m_f * right.rho, right)
    };

    let mut rho_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        rho_s[s] = mdot * up.y_s[s];
    }

    NoneqConsVar {
        rho_s,
        rho_u: mdot * up.u + p_f * nz,
        rho_v: mdot * up.v + p_f * nr,
        rho_e_tot: mdot * up.h_tot,
        rho_ev: mdot * up.e_v,
    }
}

// ─── HLLC (Toro 2009 Ch. 10, multi-species) ──────────────────────────────────

/// Multi-species two-temperature contact-preserving HLLC flux.
#[inline]
pub fn flux_hllc(left: &NoneqPrimVar, right: &NoneqPrimVar, nz: f64, nr: f64) -> NoneqConsVar {
    let tz = -nr;
    let tr = nz;

    let un_l = left.u * nz + left.v * nr;
    let ut_l = left.u * tz + left.v * tr;
    let un_r = right.u * nz + right.v * nr;
    let ut_r = right.u * tz + right.v * tr;

    let s_l = (un_l - left.a_f).min(un_r - right.a_f);
    let s_r = (un_l + left.a_f).max(un_r + right.a_f);

    if s_l >= 0.0 {
        return physical_flux_normal(left, nz, nr);
    }
    if s_r <= 0.0 {
        return physical_flux_normal(right, nz, nr);
    }

    let denom = left.rho * (s_l - un_l) - right.rho * (s_r - un_r);
    let s_star = if denom.abs() > 1e-30 {
        (right.p - left.p + left.rho * un_l * (s_l - un_l) - right.rho * un_r * (s_r - un_r))
            / denom
    } else {
        0.5 * (un_l + un_r)
    };

    let (st, un_k, ut_k, s_k) = if s_star >= 0.0 {
        (left, un_l, ut_l, s_l)
    } else {
        (right, un_r, ut_r, s_r)
    };

    let f_k = physical_flux_normal(st, nz, nr);
    let u_k = st.to_cons();

    let factor = st.rho * (s_k - un_k) / (s_k - s_star);
    let mut rho_s_star = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        rho_s_star[s] = factor * st.y_s[s];
    }
    // Star momentum rotated back to (z, r) frame: u_n^* = s_star, u_t^* = ut_k
    let uz_star = s_star * nz + ut_k * tz;
    let ur_star = s_star * nr + ut_k * tr;
    let rho_e_star = factor
        * (st.e_tot
            + (s_star - un_k) * (s_star + st.p / (st.rho * (s_k - un_k))));
    let rho_ev_star = factor * st.e_v;

    let mut f_rho_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        f_rho_s[s] = f_k.rho_s[s] + s_k * (rho_s_star[s] - u_k.rho_s[s]);
    }

    NoneqConsVar {
        rho_s: f_rho_s,
        rho_u: f_k.rho_u + s_k * (factor * uz_star - u_k.rho_u),
        rho_v: f_k.rho_v + s_k * (factor * ur_star - u_k.rho_v),
        rho_e_tot: f_k.rho_e_tot + s_k * (rho_e_star - u_k.rho_e_tot),
        rho_ev: f_k.rho_ev + s_k * (rho_ev_star - u_k.rho_ev),
    }
}

// ─── Rusanov (Local Lax–Friedrichs) ──────────────────────────────────────────

/// Multi-species two-temperature Rusanov (local Lax–Friedrichs) flux.
#[inline]
pub fn flux_rusanov(left: &NoneqPrimVar, right: &NoneqPrimVar, nz: f64, nr: f64) -> NoneqConsVar {
    let un_l = left.u * nz + left.v * nr;
    let un_r = right.u * nz + right.v * nr;
    let s_max = (un_l.abs() + left.a_f).max(un_r.abs() + right.a_f);

    let f_l = physical_flux_normal(left, nz, nr);
    let f_r = physical_flux_normal(right, nz, nr);
    let u_l = left.to_cons();
    let u_r = right.to_cons();

    let mut rho_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        rho_s[s] = 0.5 * (f_l.rho_s[s] + f_r.rho_s[s]) - 0.5 * s_max * (u_r.rho_s[s] - u_l.rho_s[s]);
    }
    NoneqConsVar {
        rho_s,
        rho_u: 0.5 * (f_l.rho_u + f_r.rho_u) - 0.5 * s_max * (u_r.rho_u - u_l.rho_u),
        rho_v: 0.5 * (f_l.rho_v + f_r.rho_v) - 0.5 * s_max * (u_r.rho_v - u_l.rho_v),
        rho_e_tot: 0.5 * (f_l.rho_e_tot + f_r.rho_e_tot) - 0.5 * s_max * (u_r.rho_e_tot - u_l.rho_e_tot),
        rho_ev: 0.5 * (f_l.rho_ev + f_r.rho_ev) - 0.5 * s_max * (u_r.rho_ev - u_l.rho_ev),
    }
}
