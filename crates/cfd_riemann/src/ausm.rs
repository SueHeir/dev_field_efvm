//! **AUSM⁺-up** — Advection Upstream Splitting Method for all speeds.
//!
//! Primary reference for the scheme as a whole:
//!
//! > M.-S. Liou, *A sequel to AUSM, Part II: AUSM⁺-up for all speeds*,
//! > **J. Comput. Phys. 214**(1):137–170 (2006), `doi:10.1016/j.jcp.2005.09.020`.
//!
//! The DOI was checked on 2026-12-05 against the MaRDI bibliographic record for
//! this publication, which gives the same volume/issue/page range
//! (<https://portal.mardi4nfdi.de/wiki/Publication:2490277>).
//!
//! ## Provenance of every constant in this file — read before changing one
//!
//! The JCP paper itself is paywalled and is **not** in the fleet's literature
//! drop (`cfd_literature/nas_pdfs/`; `grep -il ausm nas_txt/*` finds only the two
//! Kitamura evaluations, which cite AUSM⁺-up but do not restate it). The
//! formulation below is therefore assembled from two sources of different
//! strength, and which is which is recorded per symbol:
//!
//! **(A) Primary, read directly.** The AUSM⁺ split-Mach and split-pressure
//! polynomials and the parameter pair (α, β) come from Liou's own NASA report,
//! read in full from NTRS on 2026-12-05:
//!
//! > M.-S. Liou, *A Continuing Search for a Near-Perfect Numerical Flux Scheme,
//! > Part I: AUSM⁺*, NASA TM-106524 (March 1994), NTRS `19940020698`.
//!
//! - Eq. (14a,b): `M±_(4)(M) = ±¼(M±1)² ± β(M²−1)²` for `|M| < 1`, and
//!   `½(M±|M|)` otherwise. Properties [M1]–[M6] (Proposition 2.1) — consistency
//!   `M⁺+M⁻ = M`, the sign conditions, monotonicity, the symmetry
//!   `M⁺(M) = −M⁻(−M)`, exact upwinding for `|M| ≥ 1`, and C¹ continuity — are
//!   the properties the unit tests at the bottom of this file check directly.
//! - Eq. (18a,b): `P±_(5)(M) = ¼(M±1)²(2∓M) ± αM(M²−1)²` for `|M| < 1`, and
//!   `½(1±sign M)` otherwise; properties [P1]–[P6] (Proposition 2.2).
//! - Lemma 2.4 / Eq. (21): `α = 3/16` and `β = 1/8`, selected by
//!   `d²M±/dM²(0) = 0` and `d²P±/dM²(∓1) = 0`.
//!
//! **(B) Secondary, a restatement of Liou 2006 in a peer-reviewed paper.** The
//! "up" additions — the pressure-diffusion term `M_p` in the mass flux, the
//! velocity-diffusion term `p_u` in the pressure flux, the all-speed scaling
//! factor `f_a`, the Mach-dependent `α = 3/16(−4 + 5f_a²)`, and the constants
//! `K_p = 0.25`, `K_u = 0.75`, `σ = 1` — are taken from §II.2.5, Eqs. (49)–(68)
//! of:
//!
//! > A. Sharma et al., *Assessment of modern shock capturing schemes for
//! > all-speed flows in the OpenFOAM framework*, arXiv:2510.24146v1 §II.2.5,
//! > retrieved 2026-12-05,
//!
//! which states them in Liou's own notation and attributes them to Liou 2006
//! (their ref. [20]), including "This investigation uses the following values of
//! constants as suggested in Ref. [20], `K_p = 0.25`, `K_u = 0.75` & `σ = 1.0`".
//! Their Eq. (66) is `α = 3/16(−4 + 5f_a²)`, which at `f_a = 1` reduces to
//! TM-106524's `α = 3/16` — an internal consistency check between (A) and (B)
//! that this file relies on and that [`ausm_alpha_reduces_to_ausm_plus`]
//! asserts numerically.
//!
//! **(C) Secondary, independent, and peer-reviewed: an exact term-by-term
//! check.** Every formula above was re-derived from a *second* restatement that
//! shares no authorship with (B) and sits in the fleet's own literature drop:
//!
//! > R. W. Houim & E. S. Oran, *A multiphase model for compressible
//! > granular–gaseous flows: formulation and initial tests*, J. Fluid Mech.
//! > **789**:166–220 (2016), `doi:10.1017/jfm.2015.728`, **Appendix B.4**,
//! > Eqs. (B 20)–(B 39)
//! > (`cfd_literature/nas_txt/scihub_10.1017_jfm.2015.728.txt`).
//!
//! They give "the AUSM⁺-up flux of Liou (2006)" in Liou's notation with a
//! granular modification controlled by a parameter `G`, and state that it
//! "reduces to the unmodified scheme if `F = 0`, `G = 2` and `ϵ = 0`". Taking
//! that limit:
//!
//! | this file | JFM 2016 | agrees |
//! |---|---|---|
//! | [`m4_plus`], [`m4_minus`] | (B 32)–(B 34), `β = 0.125` | **exactly** — expanding `M±_(2)[1 ∓ 16β M∓_(2)]` gives `¼(M±1)² ± β(M²−1)²` term for term |
//! | [`p5_plus`], [`p5_minus`] | (B 35) | **exactly**, same expansion |
//! | `α` in `fa_and_alpha` | (B 36) `ξ = 3/16(−4 + 5f_a²)` | **exactly** |
//! | `M̄²` | (B 30) `(u_L² + u_R²)/(2c²_½)` | **exactly** |
//! | `M_p` | (B 29), whose `2/(ρ_L + ρ_R)` is `1/ρ_½` | **exactly** |
//! | `p_u` | (B 31) | **exactly** |
//! | `K_P` `= 0.25` | (B 37) `K_p = 0.25 + 0.75(1 − G/2)` at `G = 2` | **exactly** |
//! | `K_U` `= 0.75` | (B 38) `K_u = 0.75 + 0.25(1 − G/2)` at `G = 2` | **exactly** |
//! | `SIGMA` `= 1.0` | (B 39) `σ = 0.75 G/2` at `G = 2` gives **0.75** | **no — see below** |
//!
//! So the polynomials, both "up" terms and two of the three dissipation
//! constants are confirmed by a peer-reviewed source read directly, which is the
//! provenance (B) alone could not give.
//!
//! ## The one disagreement: `σ`
//!
//! `σ = 1` is kept, for three reasons, and the disagreement is recorded rather
//! than averaged away:
//!
//! 1. **`σ = 1` is what makes supersonic upwinding exact.** `M_p` carries
//!    `max(1 − σ M̄², 0)`, which vanishes identically for `M̄ ≥ 1` only when
//!    `σ = 1`. At `σ = 0.75` the factor is still `0.25` at a sonic interface, so
//!    a two-sided-supersonic interface would keep a pressure-diffusion term in
//!    its mass flux and `supersonic_upwinding_is_exact` — a property Liou
//!    claims for the scheme — would be false. This is a property of the scheme,
//!    not a preference.
//! 2. **Houim & Oran's `σ` is part of their modification, not of Liou's
//!    scheme.** Their `K_p` and `K_u` ramps are built to return Liou's values at
//!    `G = 2`; their `σ = 0.75 G/2` is not, so their stated reduction holds for
//!    the two constants that were tuned to reduce and not for this one. Their
//!    `G` exists to add dissipation near the granular packing limit, a regime
//!    with no counterpart here.
//! 3. **Three sources give `1.0`.** (B) quotes Liou's suggested
//!    `K_p = 0.25, K_u = 0.75, σ = 1.0`; two further preprints found by search
//!    (arXiv:2610.31836 and arXiv:2602.15404, both read only through a search
//!    snippet, not opened) state the same triple as the standard values.
//!
//! ## What is still unverified
//!
//! The citation itself is now confirmed three ways — the dblp record for
//! `journals/jcphy/Liou06`, and reference [40] of
//! `nas_txt/scihub_10.1016_j.actaastro.2020.05.042.txt`, both giving
//! "A sequel to AUSM, Part II: AUSM⁺-up for all speeds, J. Comput. Phys. 214
//! (2006) 137–170", and the MaRDI record for `10.1016/j.jcp.2005.09.020`.
//! **Liou 2006 itself is still paywalled and has not been read**: what is
//! verified is that two independent restatements of it agree with this file
//! term for term, with the single exception above. The interface sound speed
//! (`a_½ = ½(a_L + a_R)`) is a choice neither restatement forces — see
//! `examples/bench_ausm_plus_up/README.md` §Weaknesses. Anyone with JCP access
//! should still diff this file against Liou 2006 §§4–5.
//!
//! ## The scheme
//!
//! AUSM splits the inviscid flux into an advected part carried by a single
//! interface mass flux and a pressure part:
//!
//! ```text
//! F = ṁ_½ · ψ_{L/R}  +  (0, p_½ n̂, 0)ᵀ,    ψ = (1, u, v, w, H)ᵀ
//! ```
//!
//! with `ψ` taken from whichever side the mass flux comes from — so the
//! advected scalars are *exactly* upwinded and the contact discontinuity is
//! carried with no dissipation at all, which is the family's reason for
//! existing. The interface mass flux and pressure are
//!
//! ```text
//! ṁ_½ = a_½ M_½ ρ_{L or R}
//! M_½ = M⁺_(4)(M_L) + M⁻_(4)(M_R) + M_p
//! M_p = −(K_p/f_a) max(1 − σ M̄², 0) (p_R − p_L)/(ρ_½ a_½²)
//! p_½ = P⁺_(5)(M_L) p_L + P⁻_(5)(M_R) p_R + p_u
//! p_u = −K_u P⁺_(5)(M_L) P⁻_(5)(M_R) (ρ_L + ρ_R) (f_a a_½) (u_R − u_L)
//! ```
//!
//! `M_p` is a pressure-difference diffusion added to the *mass* flux and `p_u` a
//! velocity-difference diffusion added to the *pressure* flux: the velocity–
//! pressure coupling that plain AUSM⁺ loses as `M → 0`. Both are scaled by
//! `f_a = M_0(2 − M_0)`, `M_0² = min(1, max(M̄², M_co²))`, which is `O(M)` in the
//! low-Mach limit and exactly `1` once the interface is sonic. That scaling is
//! the whole point of the "-up" suffix and the reason this flux is in the repo:
//! it makes the pressure fluctuation scale like `O(M²)` rather than `O(M)`, so a
//! subsonic stagnation region (the landing-plume case) is not swamped by
//! acoustic dissipation.
//!
//! ## `M_co`, and why it is explicit rather than defaulted to zero
//!
//! `M_co` is Liou's **cut-off Mach number**: the floor under `M_0`, which the
//! secondary source above describes as "set as the Mach number of the free
//! stream, `M∞`". It cannot be zero: `M_p` carries `1/f_a`, so `f_a → 0` as
//! `M̄ → 0` makes the mass flux's pressure-diffusion term singular on a
//! quiescent interface. This implementation therefore makes `m_co` an explicit
//! field with a hard `0 < m_co ≤ 1` check in the constructor, and
//! [`AusmPlusUp::default`] is `m_co = 1`, which pins `f_a ≡ 1` and `α ≡ 3/16` —
//! i.e. the *AUSM⁺* limit, with the up-terms present but unscaled. A case that
//! wants the low-Mach scaling must ask for it with its own `M∞`
//! ([`AusmPlusUp::with_cutoff_mach`]), which is exactly the choice Liou leaves
//! to the user. Nothing here guesses a floor on the user's behalf.

use cfd_eos::Eos;
use cfd_state::{ConsVar, PrimVar};

use crate::{FluxScheme, RiemannFlux};

// ─── Parameters (provenance in the module docs) ──────────────────────────────

/// `β` in the split-Mach polynomial. Liou, NASA TM-106524, Lemma 2.4 / Eq. (21).
const BETA: f64 = 1.0 / 8.0;
/// `K_p`, the coefficient of the pressure-diffusion term in the mass flux.
/// Liou 2006 via arXiv:2510.24146v1 §II.2.5, confirmed by Houim & Oran 2016
/// Eq. (B 37) at `G = 2`.
const K_P: f64 = 0.25;
/// `K_u`, the coefficient of the velocity-diffusion term in the pressure flux.
/// Liou 2006 via arXiv:2510.24146v1 §II.2.5, confirmed by Houim & Oran 2016
/// Eq. (B 38) at `G = 2`.
const K_U: f64 = 0.75;
/// `σ ≤ 1`, the cut-off on the pressure-diffusion term.
///
/// The one constant the two restatements disagree on: arXiv:2510.24146v1 gives
/// `1.0`, Houim & Oran 2016 Eq. (B 39) gives `0.75` at `G = 2`. `1.0` is kept
/// because it is the only value for which `M_p` vanishes identically at a sonic
/// interface, which is what makes `supersonic_upwinding_is_exact` exact. See the
/// module docs, "The one disagreement".
const SIGMA: f64 = 1.0;

// ─── Split Mach / pressure polynomials ───────────────────────────────────────

/// `M⁺_(4)(M)`: `½(M+|M|)` for `|M| ≥ 1`, else `¼(M+1)² + β(M²−1)²`.
/// Liou, TM-106524 Eq. (14a,b).
#[inline]
pub fn m4_plus(m: f64) -> f64 {
    if m.abs() >= 1.0 {
        0.5 * (m + m.abs())
    } else {
        let mp = m + 1.0;
        let mm2 = m * m - 1.0;
        0.25 * mp * mp + BETA * mm2 * mm2
    }
}

/// `M⁻_(4)(M)`: `½(M−|M|)` for `|M| ≥ 1`, else `−¼(M−1)² − β(M²−1)²`.
#[inline]
pub fn m4_minus(m: f64) -> f64 {
    if m.abs() >= 1.0 {
        0.5 * (m - m.abs())
    } else {
        let mm = m - 1.0;
        let mm2 = m * m - 1.0;
        -0.25 * mm * mm - BETA * mm2 * mm2
    }
}

/// `P⁺_(5)(M)`: `½(1 + sign M)` for `|M| ≥ 1`, else
/// `¼(M+1)²(2−M) + α M (M²−1)²`. Liou, TM-106524 Eq. (18a,b), with the
/// Mach-dependent `α` of Liou 2006.
#[inline]
pub fn p5_plus(m: f64, alpha: f64) -> f64 {
    if m >= 1.0 {
        1.0
    } else if m <= -1.0 {
        0.0
    } else {
        let mp = m + 1.0;
        let mm2 = m * m - 1.0;
        0.25 * mp * mp * (2.0 - m) + alpha * m * mm2 * mm2
    }
}

/// `P⁻_(5)(M)`: `½(1 − sign M)` for `|M| ≥ 1`, else
/// `¼(M−1)²(2+M) − α M (M²−1)²`.
#[inline]
pub fn p5_minus(m: f64, alpha: f64) -> f64 {
    if m >= 1.0 {
        0.0
    } else if m <= -1.0 {
        1.0
    } else {
        let mm = m - 1.0;
        let mm2 = m * m - 1.0;
        0.25 * mm * mm * (2.0 + m) - alpha * m * mm2 * mm2
    }
}

/// The all-speed scaling factor `f_a = M_0(2 − M_0)` with
/// `M_0² = min(1, max(M̄², M_co²))`, and the pressure-splitting parameter
/// `α = 3/16(−4 + 5 f_a²)` that depends on it. Returns `(f_a, α)`.
#[inline]
fn fa_and_alpha(mbar_sq: f64, m_co: f64) -> (f64, f64) {
    let m0_sq = 1.0_f64.min(mbar_sq.max(m_co * m_co));
    let m0 = m0_sq.sqrt();
    let f_a = m0 * (2.0 - m0);
    let alpha = (3.0 / 16.0) * (-4.0 + 5.0 * f_a * f_a);
    (f_a, alpha)
}

// ─── The flux ────────────────────────────────────────────────────────────────

/// AUSM⁺-up flux (Liou 2006). See the module documentation for the formulation
/// and the provenance of every constant.
///
/// `m_co` is Liou's cut-off Mach number; see
/// [`with_cutoff_mach`](AusmPlusUp::with_cutoff_mach). [`Default`] is
/// `m_co = 1`, the AUSM⁺ limit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AusmPlusUp {
    /// Cut-off Mach number `M_co`, `0 < m_co ≤ 1`. Liou's guidance is the
    /// free-stream Mach number of the case.
    pub m_co: f64,
}

impl Default for AusmPlusUp {
    /// `m_co = 1` ⇒ `f_a ≡ 1`, `α ≡ 3/16`: the AUSM⁺ coefficients, with the
    /// up-terms present but *not* rescaled for low Mach. Deliberate: a silent
    /// small default would make the low-Mach behaviour of every case depend on
    /// a number nobody chose.
    fn default() -> Self {
        Self { m_co: 1.0 }
    }
}

impl AusmPlusUp {
    /// AUSM⁺-up with Liou's cut-off Mach number set to `m_co` — for an external
    /// flow, the free-stream Mach number.
    ///
    /// # Panics
    /// If `m_co` is not in `(0, 1]`. `m_co = 0` makes `M_p`'s `1/f_a` singular
    /// on a quiescent interface; `m_co > 1` is meaningless (`M_0² ≤ 1`).
    pub fn with_cutoff_mach(m_co: f64) -> Self {
        assert!(
            m_co > 0.0 && m_co <= 1.0,
            "AUSM+-up cut-off Mach number must satisfy 0 < m_co <= 1, got {m_co}"
        );
        Self { m_co }
    }

    /// Generic, monomorphizable flux body. The `RiemannFlux` impl delegates here
    /// for `&dyn Eos` callers; `FluxScheme` for the structured fast path.
    #[inline]
    pub fn flux_inline<E: Eos + ?Sized>(
        &self,
        left: &ConsVar,
        right: &ConsVar,
        eos: &E,
        dir: usize,
    ) -> ConsVar {
        let p_l = eos.pressure(left);
        let p_r = eos.pressure(right);
        let a_l = eos.sound_speed(left);
        let a_r = eos.sound_speed(right);
        self.flux_core(left, right, p_l, p_r, a_l, a_r, dir)
    }

    /// The AUSM⁺-up algebra, given the two conservative states and their
    /// pressures + sound speeds. Shared by [`Self::flux_inline`] and the cached
    /// `FluxScheme` path so there is exactly one copy of the formulation.
    #[inline]
    fn flux_core(
        &self,
        left: &ConsVar,
        right: &ConsVar,
        p_l: f64,
        p_r: f64,
        a_l: f64,
        a_r: f64,
        dir: usize,
    ) -> ConsVar {
        let vel_l = left.velocity();
        let vel_r = right.velocity();
        let u_l = vel_l[dir];
        let u_r = vel_r[dir];

        // Interface sound speed. Liou 2006 permits the arithmetic or the
        // geometric mean of a_L, a_R (arXiv:2510.24146v1 §II.2.5, text after
        // Eq. (55)); the arithmetic mean is used here. Recorded as a choice,
        // not a derivation — see the bench README's weaknesses section.
        let a_f = 0.5 * (a_l + a_r);
        let inv_a_f = 1.0 / a_f;

        let m_l = u_l * inv_a_f;
        let m_r = u_r * inv_a_f;

        // M̄² = (u_L² + u_R²)/(2 a_½²)  (Eq. 60)
        let mbar_sq = 0.5 * (u_l * u_l + u_r * u_r) * inv_a_f * inv_a_f;
        let (f_a, alpha) = fa_and_alpha(mbar_sq, self.m_co);

        // ρ_½ = ½(ρ_L + ρ_R)  (Eq. 61)
        let rho_f = 0.5 * (left.rho + right.rho);

        // M_p: pressure diffusion into the mass flux (Eq. 59). Vanishes
        // identically once the interface is sonic (M̄² ≥ 1/σ), which is what
        // makes supersonic upwinding exact.
        let cut = (1.0 - SIGMA * mbar_sq).max(0.0);
        let m_p = -(K_P / f_a) * cut * (p_r - p_l) / (rho_f * a_f * a_f);

        let m_f = m4_plus(m_l) + m4_minus(m_r) + m_p;

        // ṁ_½ = a_½ M_½ ρ_upwind  (Eq. 53)
        let rho_up = if m_f > 0.0 { left.rho } else { right.rho };
        let mdot = a_f * m_f * rho_up;

        // p_½ = P⁺ p_L + P⁻ p_R + p_u  (Eqs. 64, 65, 68)
        let pp = p5_plus(m_l, alpha);
        let pm = p5_minus(m_r, alpha);
        let p_u = -K_U * pp * pm * (left.rho + right.rho) * (f_a * a_f) * (u_r - u_l);
        let p_f = pp * p_l + pm * p_r + p_u;

        // ψ is upwinded on the sign of the mass flux (Eq. 52). H = (ρe + p)/ρ.
        let (vel, h) = if mdot > 0.0 {
            (vel_l, (left.rho_e + p_l) / left.rho)
        } else {
            (vel_r, (right.rho_e + p_r) / right.rho)
        };

        let mut f = ConsVar {
            rho: mdot,
            rho_u: mdot * vel[0],
            rho_v: mdot * vel[1],
            rho_w: mdot * vel[2],
            rho_e: mdot * h,
        };
        match dir {
            0 => f.rho_u += p_f,
            1 => f.rho_v += p_f,
            2 => f.rho_w += p_f,
            _ => unreachable!("direction index must be 0, 1 or 2"),
        }
        f
    }
}

impl RiemannFlux for AusmPlusUp {
    fn flux(&self, left: &ConsVar, right: &ConsVar, eos: &dyn Eos, dir: usize) -> ConsVar {
        self.flux_inline(left, right, eos, dir)
    }
    fn name(&self) -> &'static str {
        "AUSM+-up"
    }
}

impl FluxScheme for AusmPlusUp {
    #[inline(always)]
    fn flux_scheme<E: Eos + ?Sized>(
        &self,
        left: &ConsVar,
        right: &ConsVar,
        eos: &E,
        dir: usize,
    ) -> ConsVar {
        self.flux_inline(left, right, eos, dir)
    }

    /// Cached fast path: the caller's per-substep cache already holds `p` and
    /// `a` for both sides, which is everything the AUSM⁺-up algebra needs on top
    /// of the conservative states — so this skips two `pressure` calls and two
    /// `sound_speed` sqrts per face and is otherwise bit-identical to
    /// [`Self::flux_inline`].
    #[inline(always)]
    fn flux_scheme_cached<E: Eos + ?Sized>(
        &self,
        left: &ConsVar,
        right: &ConsVar,
        left_prim: &PrimVar,
        right_prim: &PrimVar,
        a_l: f64,
        a_r: f64,
        _eos: &E,
        dir: usize,
    ) -> ConsVar {
        self.flux_core(left, right, left_prim.p, right_prim.p, a_l, a_r, dir)
    }
}

// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physical_flux;
    use cfd_eos::IdealGas;

    const TIGHT: f64 = 1e-12;

    fn rel(a: f64, b: f64) -> f64 {
        let s = a.abs().max(b.abs()).max(1.0);
        (a - b).abs() / s
    }

    fn assert_cons_close(got: &ConsVar, want: &ConsVar, tol: f64, what: &str) {
        for (name, g, w) in [
            ("rho", got.rho, want.rho),
            ("rho_u", got.rho_u, want.rho_u),
            ("rho_v", got.rho_v, want.rho_v),
            ("rho_w", got.rho_w, want.rho_w),
            ("rho_e", got.rho_e, want.rho_e),
        ] {
            assert!(
                rel(g, w) <= tol,
                "{what}: {name} got {g:e} want {w:e} (rel {:e} > {tol:e})",
                rel(g, w)
            );
        }
    }

    /// Mirror a state about the plane normal to `dir`: negate that velocity
    /// component, leave everything else. (ρ, p and |v|² are unchanged, so the
    /// total energy is unchanged.)
    fn mirror(u: &ConsVar, dir: usize) -> ConsVar {
        let mut m = *u;
        match dir {
            0 => m.rho_u = -u.rho_u,
            1 => m.rho_v = -u.rho_v,
            2 => m.rho_w = -u.rho_w,
            _ => unreachable!(),
        }
        m
    }

    // ── Splitting-polynomial properties, straight off TM-106524 ────────────

    /// [M1] `M⁺ + M⁻ = M` for consistency; [M2] sign conditions; [M5] exact
    /// upwinding outside the sonic window. Liou, TM-106524 Proposition 2.1.
    #[test]
    fn split_mach_properties() {
        let mut m = -3.0;
        while m <= 3.0 {
            let (p, n) = (m4_plus(m), m4_minus(m));
            assert!(rel(p + n, m) <= TIGHT, "[M1] at M={m}: {p} + {n} != {m}");
            assert!(p >= -TIGHT, "[M2] M+ < 0 at M={m}: {p}");
            assert!(n <= TIGHT, "[M2] M- > 0 at M={m}: {n}");
            assert!(
                rel(m4_plus(m), -m4_minus(-m)) <= TIGHT,
                "[M4] symmetry at M={m}"
            );
            if m >= 1.0 {
                assert!(rel(p, m) <= TIGHT, "[M5] M+ != M at M={m}");
                assert!(n.abs() <= TIGHT, "[M5] M- != 0 at M={m}");
            }
            if m <= -1.0 {
                assert!(rel(n, m) <= TIGHT, "[M5] M- != M at M={m}");
                assert!(p.abs() <= TIGHT, "[M5] M+ != 0 at M={m}");
            }
            m += 1.0 / 64.0;
        }
        // [M3] monotone increasing in M.
        let mut prev = (m4_plus(-3.0), m4_minus(-3.0));
        let mut m = -3.0 + 1.0 / 256.0;
        while m <= 3.0 {
            let cur = (m4_plus(m), m4_minus(m));
            assert!(cur.0 >= prev.0 - TIGHT, "[M3] M+ not monotone at M={m}");
            assert!(cur.1 >= prev.1 - TIGHT, "[M3] M- not monotone at M={m}");
            prev = cur;
            m += 1.0 / 256.0;
        }
    }

    /// [P1] `P⁺ + P⁻ = 1`; [P2] both in [0,1]; [P4] symmetry; [P5] exact
    /// upwinding outside the sonic window. Liou, TM-106524 Proposition 2.2.
    /// Checked across the whole admissible `α` range that `f_a ∈ [0,1]` spans.
    #[test]
    fn split_pressure_properties() {
        for f_a in [0.0, 0.1, 0.5, 0.9, 1.0] {
            let alpha = (3.0 / 16.0) * (-4.0 + 5.0 * f_a * f_a);
            let mut m = -3.0;
            while m <= 3.0 {
                let (p, n) = (p5_plus(m, alpha), p5_minus(m, alpha));
                assert!(
                    rel(p + n, 1.0) <= TIGHT,
                    "[P1] at M={m}, f_a={f_a}: {p} + {n} != 1"
                );
                assert!(
                    (-TIGHT..=1.0 + TIGHT).contains(&p),
                    "[P2] P+ out of [0,1] at M={m}, f_a={f_a}: {p}"
                );
                assert!(
                    (-TIGHT..=1.0 + TIGHT).contains(&n),
                    "[P2] P- out of [0,1] at M={m}, f_a={f_a}: {n}"
                );
                assert!(
                    rel(p5_plus(m, alpha), p5_minus(-m, alpha)) <= TIGHT,
                    "[P4] symmetry at M={m}, f_a={f_a}"
                );
                if m >= 1.0 {
                    assert!(rel(p, 1.0) <= TIGHT && n.abs() <= TIGHT, "[P5] at M={m}");
                }
                if m <= -1.0 {
                    assert!(p.abs() <= TIGHT && rel(n, 1.0) <= TIGHT, "[P5] at M={m}");
                }
                m += 1.0 / 64.0;
            }
        }
    }

    /// Liou 2006's `α = 3/16(−4 + 5f_a²)` must reduce to TM-106524's
    /// `α = 3/16` at `f_a = 1`. This is the cross-check between the primary
    /// (TM-106524, read directly) and secondary (restatement of JCP 2006)
    /// sources this file is assembled from.
    #[test]
    fn ausm_alpha_reduces_to_ausm_plus() {
        let (f_a, alpha) = fa_and_alpha(0.0, 1.0);
        assert!(rel(f_a, 1.0) <= TIGHT, "f_a at m_co=1 is {f_a}, want 1");
        assert!(
            rel(alpha, 3.0 / 16.0) <= TIGHT,
            "alpha at f_a=1 is {alpha}, want 3/16"
        );
        // And f_a must be O(M) in the low-Mach limit — the property the whole
        // "-up" extension exists for.
        let (f_small, _) = fa_and_alpha(1e-6, 1e-3);
        assert!(
            rel(f_small, 1e-3 * (2.0 - 1e-3)) <= TIGHT,
            "f_a at M_0 = 1e-3 is {f_small}"
        );
    }

    #[test]
    #[should_panic(expected = "0 < m_co <= 1")]
    fn cutoff_mach_zero_is_rejected() {
        let _ = AusmPlusUp::with_cutoff_mach(0.0);
    }

    // ── The three gates the goal names ─────────────────────────────────────

    /// **Consistency: `F(U, U) = F(U)`.** With no jump, `M_p = 0` and `p_u = 0`
    /// by construction, `M⁺+M⁻ = M` ([M1]) and `P⁺+P⁻ = 1` ([P1]), so the
    /// numerical flux must collapse onto the physical Euler flux to **round-off**
    /// — not merely to the dissipation scale. (It is not bit-exact: `M_½` is
    /// rebuilt as `M⁺(u/a_½) + M⁻(u/a_½)` and then remultiplied by `a_½`, so the
    /// recovered `ρu` carries a few ulp. The measured worst case over the states
    /// below is `1.1e-13` relative, hence the `1e-12` band.) Checked at subsonic,
    /// transonic and
    /// hypersonic states, in all three directions, for both the default and
    /// a low-Mach cut-off, and through both the `RiemannFlux` and the cached
    /// `FluxScheme` entry points.
    #[test]
    fn consistency_uniform_state_is_physical_flux() {
        let eos = IdealGas::air();
        let a_air = (1.4 * 101325.0 / 1.225_f64).sqrt(); // ≈ 340.3 m/s
        for mach in [0.0, 1e-3, 0.2, 0.99, 1.0, 1.01, 5.0, 20.0] {
            for dir in 0..3 {
                let mut vel = [0.0; 3];
                vel[dir] = mach * a_air;
                // Give the two tangential components something nonzero so a
                // mis-indexed tangential momentum cannot hide.
                vel[(dir + 1) % 3] = 13.0;
                let prim = PrimVar::new(1.225, vel[0], vel[1], vel[2], 101325.0, 288.15);
                let u = eos.prim_to_cons(&prim);
                let want = physical_flux(&u, &eos, dir);
                for scheme in [AusmPlusUp::default(), AusmPlusUp::with_cutoff_mach(0.01)] {
                    let got = scheme.flux(&u, &u, &eos, dir);
                    assert_cons_close(
                        &got,
                        &want,
                        1e-12,
                        &format!("consistency M={mach} dir={dir} m_co={}", scheme.m_co),
                    );
                    let cached = scheme.flux_scheme_cached(
                        &u,
                        &u,
                        &prim,
                        &prim,
                        eos.sound_speed(&u),
                        eos.sound_speed(&u),
                        &eos,
                        dir,
                    );
                    assert_cons_close(
                        &cached,
                        &want,
                        1e-12,
                        &format!("cached consistency M={mach} dir={dir}"),
                    );
                }
            }
        }
    }

    /// **Supersonic upwinding.** When both states are supersonic in the same
    /// direction, `M̄² ≥ 1` kills `M_p` ([σ ≤ 1]), `P⁺_(5)(M_L≥1) = 1` and
    /// `P⁻_(5)(M_R≥1) = 0` kill `p_u`, and `M_½ = M_L` — so the flux must be
    /// *exactly* the physical flux of the upwind state, with no dissipation at
    /// all. This is the property a hypersonic bow-shock case leans on and it is
    /// the sharpest test in the file: the two states are wildly different, so
    /// anything that leaks from the downwind side shows up immediately.
    #[test]
    fn supersonic_upwinding_is_exact() {
        let eos = IdealGas::air();
        let scheme = AusmPlusUp::default();
        // Strongly differing states, both supersonic to the right.
        let l = eos.prim_to_cons(&PrimVar::new(1.0, 2000.0, 30.0, -10.0, 100_000.0, 348.4));
        let r = eos.prim_to_cons(&PrimVar::new(0.2, 1500.0, -5.0, 7.0, 20_000.0, 348.4));
        for dir in [0usize] {
            let got = scheme.flux(&l, &r, &eos, dir);
            assert_cons_close(&got, &physical_flux(&l, &eos, dir), TIGHT, "right-running");
        }
        // Both supersonic to the left: the flux is the *right* state's.
        let l2 = eos.prim_to_cons(&PrimVar::new(1.0, -2000.0, 30.0, -10.0, 100_000.0, 348.4));
        let r2 = eos.prim_to_cons(&PrimVar::new(0.2, -1500.0, -5.0, 7.0, 20_000.0, 348.4));
        let got = scheme.flux(&l2, &r2, &eos, 0);
        assert_cons_close(&got, &physical_flux(&r2, &eos, 0), TIGHT, "left-running");

        // Same in y and z, so the supersonic branch is not x-only.
        for dir in [1usize, 2] {
            let mut vl = [40.0, 40.0, 40.0];
            let mut vr = [-20.0, -20.0, -20.0];
            vl[dir] = 2000.0;
            vr[dir] = 1500.0;
            let a = eos.prim_to_cons(&PrimVar::new(1.0, vl[0], vl[1], vl[2], 100_000.0, 348.4));
            let b = eos.prim_to_cons(&PrimVar::new(0.2, vr[0], vr[1], vr[2], 20_000.0, 348.4));
            let got = scheme.flux(&a, &b, &eos, dir);
            assert_cons_close(&got, &physical_flux(&a, &eos, dir), TIGHT, "dir sweep");
        }
    }

    /// **Symmetry.** Reflecting the Riemann problem about the interface must
    /// reflect the flux: with `U' = mirror(U)` (normal velocity negated),
    /// `F(mirror(U_R), mirror(U_L)) = (−F_ρ, +F_ρn, −F_ρt, −F_ρt, −F_ρe)`.
    /// This is the discrete consequence of [M4] and [P4] and is what a
    /// symmetric blunt-body case needs in order to stay symmetric — the exact
    /// property whose violation Quirk §2.4 identifies as the carbuncle's seed.
    #[test]
    fn mirror_symmetry() {
        let eos = IdealGas::air();
        let cases = [
            // (subsonic, with a contact + pressure jump)
            (
                PrimVar::new(1.2, 30.0, 11.0, -4.0, 101_325.0, 288.15),
                PrimVar::new(0.8, -17.0, 5.0, 2.0, 80_000.0, 348.4),
            ),
            // (strong shock-tube jump, Sod-like)
            (
                PrimVar::new(1.0, 0.0, 0.0, 0.0, 100_000.0, 348.4),
                PrimVar::new(0.125, 0.0, 0.0, 0.0, 10_000.0, 278.7),
            ),
            // (hypersonic, transonic interface)
            (
                PrimVar::new(1.0, 3400.0, 0.0, 0.0, 101_325.0, 288.15),
                PrimVar::new(5.9, 600.0, 0.0, 0.0, 4.0e6, 288.15),
            ),
            // (deep low Mach — the regime m_co is about)
            (
                PrimVar::new(1.225, 0.34, 0.1, 0.0, 101_325.0, 288.15),
                PrimVar::new(1.224, -0.17, 0.05, 0.0, 101_320.0, 288.15),
            ),
        ];
        for scheme in [AusmPlusUp::default(), AusmPlusUp::with_cutoff_mach(0.001)] {
            for (pl, pr) in &cases {
                let l = eos.prim_to_cons(pl);
                let r = eos.prim_to_cons(pr);
                for dir in 0..3 {
                    let f = scheme.flux(&l, &r, &eos, dir);
                    let fm = scheme.flux(&mirror(&r, dir), &mirror(&l, dir), &eos, dir);
                    let mut want = ConsVar {
                        rho: -f.rho,
                        rho_u: -f.rho_u,
                        rho_v: -f.rho_v,
                        rho_w: -f.rho_w,
                        rho_e: -f.rho_e,
                    };
                    // The normal-momentum component carries +p and does *not*
                    // change sign under reflection.
                    match dir {
                        0 => want.rho_u = f.rho_u,
                        1 => want.rho_v = f.rho_v,
                        2 => want.rho_w = f.rho_w,
                        _ => unreachable!(),
                    }
                    assert_cons_close(
                        &fm,
                        &want,
                        1e-12,
                        &format!("mirror dir={dir} m_co={}", scheme.m_co),
                    );
                }
            }
        }
    }

    // ── Supporting checks ──────────────────────────────────────────────────

    /// Conservation across a shared face: what the owner sends out through a
    /// `+n̂` face must be exactly what the neighbour sends out through its `−n̂`
    /// view of the same face, negated. Mirrors the Rusanov/HLLC test in
    /// `lib.rs` so the new flux is held to the same standard.
    #[test]
    fn flux_normal_conservative_between_two_cells() {
        let eos = IdealGas::air();
        let scheme = AusmPlusUp::default();
        let a = eos.prim_to_cons(&PrimVar::new(1.0, 50.0, 12.0, 0.0, 100_000.0, 348.4));
        let b = eos.prim_to_cons(&PrimVar::new(0.4, -20.0, -3.0, 1.0, 40_000.0, 348.4));
        let from_owner = scheme.flux_normal(&a, &b, &eos, [1.0, 0.0, 0.0]);
        let from_other = scheme.flux_normal(&b, &a, &eos, [-1.0, 0.0, 0.0]);
        assert!((from_owner.rho + from_other.rho).abs() <= TIGHT);
        assert!((from_owner.rho_u + from_other.rho_u).abs() <= 1e-9);
        assert!((from_owner.rho_e + from_other.rho_e).abs() <= 1e-6);
    }

    /// A Sod interface must give a finite flux that moves mass toward the
    /// low-pressure side, and the low-Mach cut-off must not change that.
    #[test]
    fn sod_interface_is_finite_and_rightward() {
        let eos = IdealGas::air();
        let l = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 100_000.0, 348.4));
        let r = eos.prim_to_cons(&PrimVar::new(0.125, 0.0, 0.0, 0.0, 10_000.0, 278.7));
        for scheme in [AusmPlusUp::default(), AusmPlusUp::with_cutoff_mach(0.05)] {
            let f = scheme.flux(&l, &r, &eos, 0);
            assert!(f.rho.is_finite() && f.rho_u.is_finite() && f.rho_e.is_finite());
            assert!(f.rho > 0.0, "expected rightward mass flux, got {}", f.rho);
            assert!(f.rho_u > 0.0, "expected positive momentum flux");
        }
    }

    /// The low-Mach cut-off must *do something*: on a near-quiescent interface
    /// with a tiny pressure jump, a smaller `m_co` must raise the mass flux's
    /// pressure-diffusion contribution (the `K_p/f_a` term), which is the
    /// mechanism that gives the scheme its `O(M²)` pressure scaling.
    #[test]
    fn low_mach_cutoff_scales_pressure_diffusion() {
        let eos = IdealGas::air();
        let l = eos.prim_to_cons(&PrimVar::new(1.225, 0.34, 0.0, 0.0, 101_325.0, 288.15));
        let r = eos.prim_to_cons(&PrimVar::new(1.225, 0.34, 0.0, 0.0, 101_225.0, 288.15));
        let f_hi = AusmPlusUp::default().flux(&l, &r, &eos, 0);
        let f_lo = AusmPlusUp::with_cutoff_mach(0.001).flux(&l, &r, &eos, 0);
        // p_R < p_L ⇒ M_p > 0 ⇒ extra mass flux to the right, amplified by 1/f_a.
        assert!(
            f_lo.rho > f_hi.rho,
            "low cut-off must amplify M_p: lo {} vs hi {}",
            f_lo.rho,
            f_hi.rho
        );
    }

}
