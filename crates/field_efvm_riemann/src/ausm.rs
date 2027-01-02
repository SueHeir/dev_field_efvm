//! **AUSM⁺-up** — Advection Upstream Splitting Method for all speeds.
//!
//! Primary reference, **read directly from the publisher's PDF**:
//!
//! > M.-S. Liou, *A sequel to AUSM, Part II: AUSM⁺-up for all speeds*,
//! > **J. Comput. Phys. 214**(1):137–170 (2006),
//! > `doi:10.1016/j.jcp.2005.09.020`.
//!
//! The DOI, volume, page range and author affiliation (NASA Glenn Research
//! Center, MS 5-11) were read off the article's own first page and match the
//! Crossref record for `10.1016/j.jcp.2005.09.020`. The article itself (31
//! pages) was read, and every check below cites it by equation number.
//!
//! ## Provenance of every constant in this file — read before changing one
//!
//! **Every coefficient below is Liou 2006's own, by equation number.** The
//! scheme is stated in closed form in the paper's §3.3, "Algorithm: AUSM⁺-up
//! for all speeds", Eqs. (69)–(77), with the split polynomials carried forward
//! from §2, Eqs. (16)–(21) and (24). The table is the term-by-term diff of this
//! file against that section. It replaces an earlier provenance block that was
//! assembled from two secondary restatements, because the JCP paper had not
//! then been obtained.
//!
//! | this file | Liou 2006 | agrees |
//! |---|---|---|
//! | `a_f` | Eq. (69) text: `a_½` is "defined either by Eq. (30) or a simple average of `a_L` and `a_R`" | yes — **both** options the paper permits are implemented, selected by [`InterfaceSoundSpeed`]; the default is the simple average, so every result committed before 2026-12-05 reproduces |
//! | `m_l`, `m_r` `= u/a_f` | Eqs. (16), (69) | **exactly** |
//! | `mbar_sq = (u_L² + u_R²)/(2a_½²)` | Eq. (70) | **exactly** |
//! | `m0_sq = min(1, max(M̄², m_co²))` | Eq. (71) `M_0² = min(1, max(M̄², M_∞²))`, with the cut-off of Eqs. (12)–(13), `M_co = κ|M_∞|`, `κ = O(1)` | **exactly**, reading the floor as `M_co` — see "`M_co`" below |
//! | `f_a = m0(2 − m0)` | Eqs. (72) and (14), form **V.1**, which Liou says "will be used … in all calculations presented in this paper" | **exactly** |
//! | [`m4_plus`], [`m4_minus`] | Eqs. (18)–(20): `M±_(4) = M±_(2)(1 ∓ 16β M∓_(2))` for `|M| < 1`, `M±_(1)` otherwise | **exactly** — expanding with `M±_(2) = ±¼(M±1)²` gives `±¼(M±1)² ± β(M²−1)²` term for term |
//! | [`p5_plus`], [`p5_minus`] | Eq. (24): `P±_(5) = M±_(2)[(±2 − M) ∓ 16αM M∓_(2)]` for `|M| < 1`, `M±_(1)/M` otherwise | **exactly** — the same expansion gives `¼(M±1)²(2∓M) ± αM(M²−1)²` |
//! | `BETA = 1/8` | Eq. (76) `β = 1/8` | **exactly** |
//! | `alpha = 3/16(−4 + 5f_a²)` | Eq. (76) `α = 3/16(−4 + 5f_a²) ∈ [−3/4, 3/16]` | **exactly**; at `f_a = 1` it is `3/16`, TM-106524's AUSM⁺ value, which [`ausm_alpha_reduces_to_ausm_plus`] asserts |
//! | `rho_f = ½(ρ_L + ρ_R)` | Eq. (73) `ρ_½ = (ρ_L + ρ_R)/2` | **exactly** |
//! | `m_p = −(K_p/f_a)max(1 − σM̄², 0)(p_R − p_L)/(ρ_½a_½²)` | Eq. (73), third term | **exactly** |
//! | `m_f = M⁺_(4)(M_L) + M⁻_(4)(M_R) + M_p` | Eqs. (17), (73) | **exactly** |
//! | `mdot = a_½ M_½ ρ_upwind` | Eq. (74) | **exactly** |
//! | `p_u = −K_u P⁺_(5)(M_L)P⁻_(5)(M_R)(ρ_L + ρ_R)(f_a a_½)(u_R − u_L)` | Eq. (75), third term | **exactly** |
//! | `p_f = P⁺_(5)p_L + P⁻_(5)p_R + p_u` | Eq. (75) | **exactly** |
//! | `f = ṁ_½ ψ_upwind + p_½ n̂` | Eq. (77) | **exactly** |
//! | `K_P = 0.25` | §3.3, final sentence: "In all calculations, we set `K_p = 0.25`, `K_u = 0.75` and `σ = 1.0`" | **exactly** |
//! | `K_U = 0.75` | same sentence | **exactly** |
//! | `SIGMA = 1.0` | same sentence | **exactly** |
//!
//! The admissible ranges `0 ≤ K_p ≤ 1` and `σ ≤ 1` (Eq. 73) and `0 ≤ K_u ≤ 1`
//! (Eq. 76) are the paper's own; the three values above are the ones it used
//! for every result in it, including the Quirk cases of §4.
//!
//! ### What the primary settled that the secondary sources could not
//!
//! The previous version of this file took the "up" terms from two secondary
//! restatements — A. Sharma et al., arXiv:2510.24146v1 §II.2.5 Eqs. (49)–(68),
//! and R. W. Houim & E. S. Oran, *J. Fluid Mech.* **789**:166–220 (2016),
//! Appendix B.4 Eqs. (B 20)–(B 39), `doi:10.1017/jfm.2015.728` — which agreed
//! with each other and with this file on every symbol **except `σ`**: Houim &
//! Oran's `σ = 0.75 G/2` gives `0.75` in the very limit they say reduces to
//! Liou's scheme. That disagreement was recorded here unresolved, with `σ = 1`
//! kept on the argument that only `σ = 1` makes `max(1 − σM̄², 0)` vanish at a
//! sonic interface.
//!
//! **Liou 2006 §3.3 states `σ = 1.0`.** The disagreement is resolved in favour
//! of this file: Houim & Oran's `σ` ramp belongs to their granular
//! modification, and their stated `G = 2` reduction holds for `K_p` and `K_u`
//! but not for `σ`. No number in this file changed; what changed is that the
//! constant is primary-sourced instead of argued for.
//!
//! Three further things the primary confirms that were previously inferred:
//!
//! - `f_a` is Eq. (14)'s **simple** form `M_0(2 − M_0)`, not Eq. (11)'s
//!   preconditioner-derived form — Liou states Eq. (14) is what he used
//!   throughout, "because of its simplicity", having found "little differences"
//!   between the two.
//! - `α`'s admissible range is `[−3/4, 3/16]` (Eqs. 50, 76), so the
//!   `f_a`-dependent `α` sweeps that whole range as `f_a: 1 → 0`. The unit test
//!   `p5_properties_hold` checks [P1]–[P4] across the range rather than at
//!   `α = 3/16` alone.
//! - The `f_a` scaling multiplies `a_½` in `p_u` and **nowhere else** besides
//!   `M_p`'s `1/f_a`: "only in the pressure flux is the numerical speed of
//!   sound used, which is scaled by the factor `f_a`, but nowhere else" (§3.3,
//!   after Eq. 77). This file's `a_f` is unscaled in `m_l`, `m_r`, `mbar_sq`
//!   and `mdot`, which is that statement.
//!
//! ### The interface speed of sound: three forms, one flag
//!
//! Eq. (69) says only that `a_½` is "defined either by Eq. (30) or a simple
//! average of `a_L` and `a_R`". Those are *not* equivalent, and §2.3 is where
//! the difference is decided. All three forms below are implemented and
//! selected by [`InterfaceSoundSpeed`]; the provenance is Liou 2006 §2.3
//! "Choice of interface speed of sound `a_½`", Eqs. (28)–(30).
//!
//! | variant | formula | Liou 2006 | what §2.3 says it does |
//! |---|---|---|---|
//! | [`InterfaceSoundSpeed::ArithmeticMean`] | `a_½ = ½(a_L + a_R)` | Eq. (69), second option | nothing is claimed for it; it is permitted, not derived |
//! | [`InterfaceSoundSpeed::ExactShock`] | `a_½ = min(â_L, â_R)`, `â = a*²/max(a*, |u|)` | **Eq. (28)** with **Eq. (29)** | §2.3.1: "a stationary shock is exactly preserved" (Fig. 4). §2.3.2: it also preserves an **entropy-violating expansion shock** (Fig. 5, left) |
//! | [`InterfaceSoundSpeed::EntropyFix`] | `â_L = a*²/max(a*, u_L)`, `â_R = a*²/max(a*, −u_R)`, `a_½ = min(â_L, â_R)` | **Eq. (30)** | §2.3.2: "a slight modification of Eq. (28) will just cure the problem by simply incorporating the information of flow direction". "The initial entropy-violating jump states now turn into a smooth expanding flow, as seen in Fig. 6" |
//!
//! with the **critical** speed of sound of Eq. (29),
//!
//! ```text
//! a*² = [2(γ − 1)/(γ + 1)] H_t
//! ```
//!
//! `a*` is "the critical speed of sound evaluated when the local Mach number is
//! unity" (Liou 2006, text after Eq. 28). The sign flip in `â_R` is the whole
//! of Eq. (30): for a compression shock (`u_R > 0`) it changes nothing, because
//! `max(a*, −u_R) = a* = max(a*, u_R)` whenever the downstream state is
//! subsonic; for the reversed (expansion-shock) data it replaces `a_½ = u_L`
//! with `a_½ = a*`, which is exactly what stops the scheme from reproducing the
//! Rankine–Hugoniot flux of a discontinuity the entropy condition forbids. That
//! algebra is derived in full, and asserted as four unit tests, in
//! [`tests::eq30_differs_from_eq28_only_on_the_inverse_shock`] and its
//! neighbours; it is measured end-to-end in
//! `examples/bench_ausm_entropy_fix/README.md`.
//!
//! #### Two readings of Eq. (29) under direction splitting — and which is used
//!
//! Liou's §2.3 is 1-D, where `H_t = h + u²/2` is unambiguous. In a
//! direction-split multi-D flux there are two candidates: the **full** total
//! enthalpy `H_t = (ρE + p)/ρ = h + |v|²/2`, and the **normal-frame** one
//! `H_n = h + u_n²/2`, which drops the tangential kinetic energy. This file
//! uses `H_n`, for a reason that is measured rather than asserted: Eq. (28)'s
//! exact-shock property rests on the Prandtl relation `u_L u_R = a*²`, which is
//! a statement about the *normal* components only. With `H_t` and a nonzero
//! tangential velocity, `a*` is inflated by `u_t²/2` and the Prandtl relation —
//! hence the exactness — fails. [`tests::eq28_exact_shock_survives_a_tangential_velocity`]
//! asserts exactness at `u_t = 0.7 a_L` under the `H_n` reading, and that it
//! would be lost (by ~2 % of the momentum flux) under the `H_t` one. The two
//! readings coincide whenever `u_t = 0`, which covers all of Liou's 1-D figures.
//! This is an interpretation of Eq. (29) under splitting, not a statement in
//! the paper, and it is recorded as such.
//!
//! #### Where `γ` comes from
//!
//! Eq. (29) needs `γ`, which the [`Eos`] trait does not expose. It is recovered
//! locally from the state the flux already has, `γ = ρa²/p`, which is exact for
//! a calorically perfect gas — the only gas Eq. (29) is derived for ("In the
//! case of perfect gas, this can be expressed in terms of total enthalpy").
//! For a future real-gas EOS this is the local isentropic exponent, and Eq. (29)
//! itself would need rederiving; [`tests::gamma_is_recovered_from_the_state`]
//! pins the identity.
//!
//! The AUSM⁺ split polynomials and the `(α, β) = (3/16, 1/8)` selection
//! argument (`d²M±/dM²(0) = 0`, `d²P±/dM²(∓1) = 0`) are also in Liou's own
//! earlier report, read in full from NTRS:
//!
//! > M.-S. Liou, *A Continuing Search for a Near-Perfect Numerical Flux
//! > Scheme, Part I: AUSM⁺*, NASA TM-106524 (March 1994), NTRS `19940020698`,
//! > Eqs. (14a,b), (18a,b), (21), Propositions 2.1–2.2, Lemma 2.4.
//!
//! Its properties [M1]–[M6] and [P1]–[P6] are what the unit tests at the
//! bottom of this file assert directly.
//!
//! **TM-106524 §2.3 is also the origin of Eq. (28) above**, and the two agree:
//! its **Lemma 2.6, Eq. (25)** gives `a_{j+1/2} = a*²/u_j` as the speed that
//! "exactly captures the shock without any intermediate states" for a
//! supersonic upstream state, and its **Eq. (27)** generalises that to
//! `a_{j+1/2} = min(â_L, â_R)`, `â = a*·min(1, a*/|u|)` — algebraically
//! identical to Liou 2006 Eq. (28)'s `â = a*²/max(a*, |u|)`, since
//! `a*·min(1, a*/|u|) = min(a*, a*²/|u|) = a*²/max(a*, |u|)`. Its proof closes
//! on the Prandtl relation and `a*² = [2(γ−1)/(γ+1)] h_t`, i.e. Eq. (29). That
//! identity is asserted by
//! [`tests::eq28_matches_tm106524_eq25_on_the_stationary_shock`]; the
//! quotations and the full algebra are in
//! `examples/bench_ausm_entropy_fix/TM-106524-CROSSCHECK.md`. TM-106524 has
//! **no** Eq. (30) — the flow-direction sign flip is new in the 2006 paper —
//! but it does already name `½(a_j + a_{j+1})` as an alternative usable "at the
//! expense of losing the above exact property", which is what
//! [`InterfaceSoundSpeed::ArithmeticMean`] gives up.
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
//! `M_co` is Liou's **cut-off Mach number**, Eq. (13): `M_co = κ|M_∞|` with
//! `κ = O(1)`, the floor under `M_0`. Liou: "The cut-off parameter `M_co` is
//! nominally specified as `O(M_∞)` and should avoid becoming zero, which could
//! lead to a floating point error." It cannot be zero: `M_p` carries `1/f_a`,
//! so `f_a → 0` as `M̄ → 0` makes the mass flux's pressure-diffusion term
//! singular on a quiescent interface. This implementation therefore makes `m_co` an explicit
//! field with a hard `0 < m_co ≤ 1` check in the constructor, and
//! [`AusmPlusUp::default`] is `m_co = 1`, which pins `f_a ≡ 1` and `α ≡ 3/16` —
//! i.e. the *AUSM⁺* limit, with the up-terms present but unscaled. A case that
//! wants the low-Mach scaling must ask for it with its own `M∞`
//! ([`AusmPlusUp::with_cutoff_mach`]), which is exactly the choice Liou leaves
//! to the user ("For a problem where no obvious representative Mach number can
//! be identified, such as the shock tube problem, other characteristic
//! parameters must be introduced"). Nothing here guesses a floor on the user's
//! behalf.

use field_efvm_eos::Eos;
use field_efvm_state::{ConsVar, PrimVar};

use crate::{FluxScheme, RiemannFlux};

// ─── Parameters (provenance in the module docs) ──────────────────────────────

/// `β` in the split-Mach polynomial. Liou 2006 Eq. (76); Liou, NASA
/// TM-106524, Lemma 2.4 / Eq. (21), which derives it.
const BETA: f64 = 1.0 / 8.0;
/// `K_p`, the coefficient of the pressure-diffusion term in the mass flux.
/// Liou 2006 §3.3, final sentence ("we set `K_p = 0.25`, `K_u = 0.75` and
/// `σ = 1.0`"); admissible range `0 ≤ K_p ≤ 1` is Eq. (73)'s.
const K_P: f64 = 0.25;
/// `K_u`, the coefficient of the velocity-diffusion term in the pressure flux.
/// Liou 2006 §3.3, same sentence; admissible range `0 ≤ K_u ≤ 1` is Eq. (76)'s.
const K_U: f64 = 0.75;
/// `σ ≤ 1`, the cut-off on the pressure-diffusion term. Liou 2006 §3.3, same
/// sentence; the bound `σ ≤ 1` is Eqs. (21) and (73)'s.
///
/// This is the one constant the two secondary restatements disagreed on — see
/// the module docs, "What the primary settled". The primary's `1.0` is also
/// the only value for which `M_p` vanishes identically at a sonic interface,
/// which is what makes `supersonic_upwinding_is_exact` exact.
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

// ─── Interface speed of sound ────────────────────────────────────────────────

/// Which of Liou's interface speeds of sound `a_½` the flux uses.
///
/// Liou 2006 Eq. (69) permits two forms without choosing between them; §2.3
/// ("Choice of interface speed of sound `a_½`") is where the choice is argued,
/// and it names three. See the module documentation for the full table, the
/// derivation, and the two readings of Eq. (29) under direction splitting.
///
/// [`Default`] is [`ArithmeticMean`](Self::ArithmeticMean): it is what this
/// crate shipped before the other two existed, so every committed result stays
/// reproducible without re-running it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum InterfaceSoundSpeed {
    /// `a_½ = ½(a_L + a_R)` — Liou 2006 Eq. (69), "a simple average of `a_L`
    /// and `a_R`". Permitted by the paper; nothing is proved about it. Neither
    /// exact for a stationary shock nor entropy-satisfying.
    #[default]
    ArithmeticMean,
    /// Liou 2006 **Eq. (28)** with **Eq. (29)**:
    /// `a_½ = min(â_L, â_R)`, `â = a*²/max(a*, |u|)`, `a*² = 2(γ−1)/(γ+1) H_t`.
    ///
    /// §2.3.1: "a stationary shock is exactly preserved" (Fig. 4). §2.3.2: the
    /// same exactness means it *also* preserves an entropy-violating expansion
    /// shock (Fig. 5, left) — which is why Eq. (30) exists.
    ExactShock,
    /// Liou 2006 **Eq. (30)** with **Eq. (29)** — the entropy fix:
    /// `â_L = a*²/max(a*, u_L)`, `â_R = a*²/max(a*, −u_R)`,
    /// `a_½ = min(â_L, â_R)`.
    ///
    /// §2.3.2: Eq. (28) "incorporating the information of flow direction"
    /// through one sign change. Keeps the exact stationary shock of Eq. (28),
    /// and turns the entropy-violating jump "into a smooth expanding flow, as
    /// seen in Fig. 6". This is the form Liou's Figs. 5/6 identify as the one
    /// satisfying the entropy condition.
    ///
    /// It is no cure for shock instability: in Quirk's duct the shock gets rougher with it (0.35 of the
    /// pressure jump) than with the default (0.25), where 0.01 is allowed. Against that there is
    /// `field_efvm_solver::ShockAlignedDissipationPlugin`.
    EntropyFix,
}

impl InterfaceSoundSpeed {
    /// Short machine-readable key, used in benchmark records and CLI flags.
    pub fn key(self) -> &'static str {
        match self {
            InterfaceSoundSpeed::ArithmeticMean => "mean",
            InterfaceSoundSpeed::ExactShock => "eq28",
            InterfaceSoundSpeed::EntropyFix => "eq30",
        }
    }
    /// Parse [`key`](Self::key).
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "mean" | "arithmetic_mean" => InterfaceSoundSpeed::ArithmeticMean,
            "eq28" | "exact_shock" => InterfaceSoundSpeed::ExactShock,
            "eq30" | "entropy_fix" => InterfaceSoundSpeed::EntropyFix,
            _ => return None,
        })
    }
    /// Human-readable label with the governing equation number.
    pub fn label(self) -> &'static str {
        match self {
            InterfaceSoundSpeed::ArithmeticMean => "arithmetic mean (Eq. 69)",
            InterfaceSoundSpeed::ExactShock => "exact-shock (Eq. 28)",
            InterfaceSoundSpeed::EntropyFix => "entropy-fix (Eq. 30)",
        }
    }
}

/// The critical speed of sound `a*` of Liou 2006 **Eq. (29)**,
/// `a*² = [2(γ−1)/(γ+1)] H_t`, evaluated on one side of the interface from the
/// quantities the flux already holds.
///
/// `h_n` is the **normal-frame** total enthalpy `h + u_n²/2` (see the module
/// docs for why the tangential kinetic energy is excluded), and `γ` is
/// recovered as `ρa²/p`, exact for a calorically perfect gas.
#[inline]
pub fn critical_sound_speed(rho: f64, p: f64, a: f64, h_n: f64) -> f64 {
    let gamma = rho * a * a / p;
    (2.0 * (gamma - 1.0) / (gamma + 1.0) * h_n).sqrt()
}

// ─── The flux ────────────────────────────────────────────────────────────────

/// AUSM⁺-up flux (Liou 2006). See the module documentation for the formulation
/// and the provenance of every constant.
///
/// `m_co` is Liou's cut-off Mach number; see
/// [`with_cutoff_mach`](AusmPlusUp::with_cutoff_mach). [`Default`] is
/// `m_co = 1`, the AUSM⁺ limit. `sound_speed` selects the interface speed of
/// sound; see [`InterfaceSoundSpeed`] and
/// [`with_sound_speed`](AusmPlusUp::with_sound_speed).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AusmPlusUp {
    /// Cut-off Mach number `M_co`, `0 < m_co ≤ 1`. Liou's guidance is the
    /// free-stream Mach number of the case.
    pub m_co: f64,
    /// Which of Liou's three interface speeds of sound to use. Default
    /// [`InterfaceSoundSpeed::ArithmeticMean`].
    pub sound_speed: InterfaceSoundSpeed,
}

impl Default for AusmPlusUp {
    /// `m_co = 1` ⇒ `f_a ≡ 1`, `α ≡ 3/16`: the AUSM⁺ coefficients, with the
    /// up-terms present but *not* rescaled for low Mach. Deliberate: a silent
    /// small default would make the low-Mach behaviour of every case depend on
    /// a number nobody chose. `sound_speed` defaults to the arithmetic mean,
    /// which is what this crate shipped before the other two forms existed.
    fn default() -> Self {
        Self {
            m_co: 1.0,
            sound_speed: InterfaceSoundSpeed::ArithmeticMean,
        }
    }
}

impl AusmPlusUp {
    /// AUSM⁺-up with Liou's cut-off Mach number set to `m_co` — for an external
    /// flow, the free-stream Mach number. The interface speed of sound is the
    /// default arithmetic mean; chain [`with_sound_speed`](Self::with_sound_speed)
    /// to change it.
    ///
    /// # Panics
    /// If `m_co` is not in `(0, 1]`. `m_co = 0` makes `M_p`'s `1/f_a` singular
    /// on a quiescent interface; `m_co > 1` is meaningless (`M_0² ≤ 1`).
    pub fn with_cutoff_mach(m_co: f64) -> Self {
        assert!(
            m_co > 0.0 && m_co <= 1.0,
            "AUSM+-up cut-off Mach number must satisfy 0 < m_co <= 1, got {m_co}"
        );
        Self {
            m_co,
            sound_speed: InterfaceSoundSpeed::ArithmeticMean,
        }
    }

    /// Select the interface speed of sound `a_½` (Liou 2006 §2.3, Eqs. 28–30).
    pub fn with_sound_speed(mut self, sound_speed: InterfaceSoundSpeed) -> Self {
        self.sound_speed = sound_speed;
        self
    }

    /// `a_½`, per Liou 2006 §2.3 / Eq. (69), for the selected variant.
    ///
    /// `u_l`/`u_r` are the **normal** velocity components (`V·n̂`) and `h_l`/`h_r`
    /// the normal-frame total enthalpies `h + u_n²/2`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn interface_sound_speed(
        &self,
        rho_l: f64,
        rho_r: f64,
        p_l: f64,
        p_r: f64,
        a_l: f64,
        a_r: f64,
        u_l: f64,
        u_r: f64,
        h_l: f64,
        h_r: f64,
    ) -> f64 {
        match self.sound_speed {
            InterfaceSoundSpeed::ArithmeticMean => 0.5 * (a_l + a_r),
            InterfaceSoundSpeed::ExactShock => {
                // Eq. (28): â = a*²/max(a*, |u|), a_½ = min(â_L, â_R).
                let as_l = critical_sound_speed(rho_l, p_l, a_l, h_l);
                let as_r = critical_sound_speed(rho_r, p_r, a_r, h_r);
                let ah_l = as_l * as_l / as_l.max(u_l.abs());
                let ah_r = as_r * as_r / as_r.max(u_r.abs());
                ah_l.min(ah_r)
            }
            InterfaceSoundSpeed::EntropyFix => {
                // Eq. (30): the one sign change — â_R uses max(a*, −u_R).
                let as_l = critical_sound_speed(rho_l, p_l, a_l, h_l);
                let as_r = critical_sound_speed(rho_r, p_r, a_r, h_r);
                let ah_l = as_l * as_l / as_l.max(u_l);
                let ah_r = as_r * as_r / as_r.max(-u_r);
                ah_l.min(ah_r)
            }
        }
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

        // Interface sound speed, Liou 2006 §2.3 / Eq. (69). Selected by
        // `self.sound_speed`; see `InterfaceSoundSpeed` and the module docs.
        // The enthalpies passed in are NORMAL-FRAME total enthalpies
        // H_n = h + u_n²/2 = H_t − ½(|v|² − u_n²), which is the reading of
        // Eq. (29) under which Eq. (28)'s exact-shock property survives
        // direction splitting (module docs, and the unit test
        // `eq28_exact_shock_survives_a_tangential_velocity`).
        let a_f = match self.sound_speed {
            InterfaceSoundSpeed::ArithmeticMean => 0.5 * (a_l + a_r),
            _ => {
                let ht_l = (left.rho_e + p_l) / left.rho;
                let ht_r = (right.rho_e + p_r) / right.rho;
                let vsq_l = vel_l[0] * vel_l[0] + vel_l[1] * vel_l[1] + vel_l[2] * vel_l[2];
                let vsq_r = vel_r[0] * vel_r[0] + vel_r[1] * vel_r[1] + vel_r[2] * vel_r[2];
                let hn_l = ht_l - 0.5 * (vsq_l - u_l * u_l);
                let hn_r = ht_r - 0.5 * (vsq_r - u_r * u_r);
                self.interface_sound_speed(
                    left.rho, right.rho, p_l, p_r, a_l, a_r, u_l, u_r, hn_l, hn_r,
                )
            }
        };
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
        match self.sound_speed {
            InterfaceSoundSpeed::ArithmeticMean => "AUSM+-up",
            InterfaceSoundSpeed::ExactShock => "AUSM+-up (a_1/2 Eq. 28)",
            InterfaceSoundSpeed::EntropyFix => "AUSM+-up (a_1/2 Eq. 30)",
        }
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
    use field_efvm_eos::IdealGas;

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
        let got = scheme.flux(&l, &r, &eos, 0);
        assert_cons_close(&got, &physical_flux(&l, &eos, 0), TIGHT, "right-running");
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

// ─────────────────────────────────────────────────────────────────────────────
// Interface-speed-of-sound tests: Liou 2006 §2.3, Eqs. (28)–(30).
//
// These are deliberately kept in a module of their own: they are not
// properties of the split polynomials ([M1]–[M6]/[P1]–[P6], above) but of the
// one quantity Eq. (69) leaves open.
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod sound_speed_tests {
    use super::*;
    use crate::physical_flux_inline;
    use field_efvm_eos::IdealGas;

    const TIGHT: f64 = 1e-13;

    fn rel(a: f64, b: f64) -> f64 {
        let s = a.abs().max(b.abs()).max(1.0);
        (a - b).abs() / s
    }

    /// The two states either side of a **stationary normal shock**, derived
    /// here from the Rankine–Hugoniot conditions rather than quoted.
    ///
    /// Writing `[·]` for the jump, a steady 1-D discontinuity with no source
    /// conserves the three fluxes exactly:
    ///
    /// ```text
    /// [ρu] = 0,   [ρu² + p] = 0,   [ρu H] = 0,   H = a²/(γ−1) + u²/2
    /// ```
    ///
    /// Eliminating `ρ₂`, `u₂`, `p₂` between them (standard algebra: divide the
    /// momentum jump by the mass jump, substitute `a² = γp/ρ`, and use the mass
    /// jump in the enthalpy jump) gives, with `M₁ = u₁/a₁ > 1`,
    ///
    /// ```text
    /// ρ₂/ρ₁ = (γ+1)M₁² / ((γ−1)M₁² + 2)
    /// p₂/p₁ = (2γM₁² − (γ−1)) / (γ+1)
    /// u₂    = ρ₁u₁/ρ₂                      (mass)
    /// M₂²   = (1 + (γ−1)M₁²/2) / (γM₁² − (γ−1)/2)
    /// ```
    ///
    /// The three jump conditions and the Prandtl relation `u₁u₂ = a*²` are
    /// *asserted* on the returned states by
    /// [`rankine_hugoniot_states_satisfy_the_jump_conditions`], so nothing here
    /// is taken on trust.
    ///
    /// `u_t` is a uniform tangential velocity added to both states (continuous
    /// across a normal shock), used to probe the direction-splitting reading of
    /// Eq. (29).
    fn stationary_shock(
        gas: IdealGas,
        rho1: f64,
        p1: f64,
        mach1: f64,
        u_t: f64,
    ) -> (ConsVar, ConsVar) {
        let g = gas.gamma;
        let a1 = (g * p1 / rho1).sqrt();
        let u1 = mach1 * a1;
        let m1sq = mach1 * mach1;
        let rho2 = rho1 * ((g + 1.0) * m1sq) / ((g - 1.0) * m1sq + 2.0);
        let p2 = p1 * (2.0 * g * m1sq - (g - 1.0)) / (g + 1.0);
        let u2 = rho1 * u1 / rho2;
        let cons = |rho: f64, u: f64, p: f64| {
            let ke = 0.5 * rho * (u * u + u_t * u_t);
            ConsVar::new(rho, rho * u, rho * u_t, 0.0, p / (g - 1.0) + ke)
        };
        (cons(rho1, u1, p1), cons(rho2, u2, p2))
    }

    /// `a*` from Eq. (29) for a state, taking the **normal-frame** enthalpy.
    fn a_star(gas: IdealGas, u: &ConsVar, dir: usize) -> f64 {
        let p = gas.pressure(u);
        let a = gas.sound_speed(u);
        let vel = u.velocity();
        let ht = (u.rho_e + p) / u.rho;
        let vsq = vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2];
        let hn = ht - 0.5 * (vsq - vel[dir] * vel[dir]);
        critical_sound_speed(u.rho, p, a, hn)
    }

    /// The derivation itself: the states returned by [`stationary_shock`] must
    /// satisfy the three jump conditions and the Prandtl relation `u₁u₂ = a*²`
    /// to round-off. Without this, every exactness claim below would be a claim
    /// about an arbitrary state pair.
    #[test]
    fn rankine_hugoniot_states_satisfy_the_jump_conditions() {
        let gas = IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        };
        for &mach1 in &[1.5, 2.0, 3.0, 6.0, 12.0] {
            let (l, r) = stationary_shock(gas, 1.2, 1.0e5, mach1, 0.0);
            let fl = physical_flux_inline(&l, &gas, 0);
            let fr = physical_flux_inline(&r, &gas, 0);
            for (name, a, b) in [
                ("mass", fl.rho, fr.rho),
                ("momentum", fl.rho_u, fr.rho_u),
                ("energy", fl.rho_e, fr.rho_e),
            ] {
                assert!(
                    rel(a, b) <= TIGHT,
                    "M1={mach1}: {name} flux jump {a:e} vs {b:e} (rel {:e})",
                    rel(a, b)
                );
            }
            // Prandtl: u1 u2 = a*^2, and a* is the same on both sides because
            // H_t is continuous. This is the relation Eq. (28)'s exactness rests on.
            let as_l = a_star(gas, &l, 0);
            let as_r = a_star(gas, &r, 0);
            assert!(rel(as_l, as_r) <= TIGHT, "M1={mach1}: a* not continuous");
            let u1 = l.rho_u / l.rho;
            let u2 = r.rho_u / r.rho;
            assert!(
                rel(u1 * u2, as_l * as_l) <= TIGHT,
                "M1={mach1}: Prandtl u1 u2 = {:e} != a*^2 = {:e}",
                u1 * u2,
                as_l * as_l
            );
        }
    }

    /// Liou 2006 §2.3.1, Fig. 4: with `a_½` from Eq. (28) — **and** from
    /// Eq. (30), since the sign flip is inert for a compression shock — the
    /// AUSM⁺-up flux at a stationary-shock interface is *exactly* the
    /// Rankine–Hugoniot flux, so the discontinuity cannot move. The arithmetic
    /// mean of Eq. (69) is not, and the test records by how much.
    #[test]
    fn eq28_and_eq30_give_the_exact_stationary_shock_flux() {
        let gas = IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        };
        for &mach1 in &[1.5, 2.0, 3.0, 6.0, 12.0] {
            let (l, r) = stationary_shock(gas, 1.2, 1.0e5, mach1, 0.0);
            let exact = physical_flux_inline(&l, &gas, 0);
            for ss in [
                InterfaceSoundSpeed::ExactShock,
                InterfaceSoundSpeed::EntropyFix,
            ] {
                let f = AusmPlusUp::with_cutoff_mach(1.0)
                    .with_sound_speed(ss)
                    .flux_inline(&l, &r, &gas, 0);
                for (name, g, w) in [
                    ("rho", f.rho, exact.rho),
                    ("rho_u", f.rho_u, exact.rho_u),
                    ("rho_e", f.rho_e, exact.rho_e),
                ] {
                    assert!(
                        rel(g, w) <= TIGHT,
                        "M1={mach1} {}: {name} {g:e} != exact {w:e} (rel {:e})",
                        ss.key(),
                        rel(g, w)
                    );
                }
            }
            // The mean must be *visibly* wrong, or the test above proves nothing.
            let f_mean = AusmPlusUp::with_cutoff_mach(1.0).flux_inline(&l, &r, &gas, 0);
            assert!(
                rel(f_mean.rho, exact.rho) > 1e-3,
                "M1={mach1}: arithmetic mean unexpectedly exact ({:e})",
                rel(f_mean.rho, exact.rho)
            );
        }
    }

    /// **The TM-106524 cross-check, as an assertion.**
    ///
    /// Liou, NASA TM-106524 (March 1994) §2.3 "Definition of `a_{j+1/2}`",
    /// Lemma 2.6 Eq. (25): for a stationary shock whose upstream state is
    /// supersonic (`u_L > a*`),
    ///
    /// ```text
    /// a_{j+1/2} = a*² / u_L                                            (25)
    /// ```
    ///
    /// "exactly captures the shock without any intermediate states". Its
    /// Eq. (27) generalises this to `â = a* · min(1, a*/|u|)`, which is
    /// algebraically the same as Liou 2006 Eq. (28)'s `â = a*²/max(a*, |u|)`
    /// because `a*·min(1, a*/|u|) = min(a*, a*²/|u|) = a*²/max(a*, |u|)`.
    ///
    /// This asserts the identity that cross-check rests on, rather than only
    /// stating it in prose: the `a_½` that [`InterfaceSoundSpeed::ExactShock`]
    /// computes from Eq. (28) equals TM-106524 Eq. (25)'s `a*²/u_L`, and
    /// equals the post-shock velocity `u_R` (the proof's own intermediate
    /// result, `a_{1/2} = u_R = u_i`), over a range of shock strengths.
    ///
    /// Provenance and the full quotations:
    /// `examples/bench_ausm_entropy_fix/TM-106524-CROSSCHECK.md`.
    #[test]
    fn eq28_matches_tm106524_eq25_on_the_stationary_shock() {
        let gas = IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        };
        for &mach1 in &[1.5, 2.0, 3.0, 6.0, 12.0] {
            let (l, r) = stationary_shock(gas, 1.2, 1.0e5, mach1, 0.0);
            let u_l = l.velocity()[0];
            let u_r = r.velocity()[0];
            let astar = a_star(gas, &l, 0);

            // TM-106524 Eq. (25), evaluated directly.
            let tm_eq25 = astar * astar / u_l;

            // Liou 2006 Eq. (28), as the flux actually computes it.
            let eq28 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::ExactShock)
                .interface_sound_speed(
                    l.rho,
                    r.rho,
                    gas.pressure(&l),
                    gas.pressure(&r),
                    gas.sound_speed(&l),
                    gas.sound_speed(&r),
                    u_l,
                    u_r,
                    (l.rho_e + gas.pressure(&l)) / l.rho,
                    (r.rho_e + gas.pressure(&r)) / r.rho,
                );

            assert!(
                rel(eq28, tm_eq25) <= TIGHT,
                "M1={mach1}: Liou 2006 Eq. (28) a_1/2 {eq28:e} != TM-106524 \
                 Eq. (25) a*^2/u_L {tm_eq25:e} (rel {:e})",
                rel(eq28, tm_eq25)
            );
            // The proof's own intermediate result: a_{1/2} = u_R = u_i.
            assert!(
                rel(eq28, u_r) <= TIGHT,
                "M1={mach1}: a_1/2 {eq28:e} != post-shock u_R {u_r:e} (rel {:e})",
                rel(eq28, u_r)
            );
            // And TM-106524 Eq. (27) == Liou 2006 Eq. (28), both branches:
            // supersonic side picks a*^2/|u|, subsonic side picks a*.
            for (u, tag) in [(u_l, "L/supersonic"), (u_r, "R/subsonic")] {
                let tm_eq27 = astar * (1.0f64).min(astar / u.abs());
                let liou_eq28 = astar * astar / astar.max(u.abs());
                assert!(
                    rel(tm_eq27, liou_eq28) <= TIGHT,
                    "M1={mach1} {tag}: TM-106524 Eq. (27) {tm_eq27:e} != \
                     Liou 2006 Eq. (28) {liou_eq28:e}"
                );
            }
        }
    }

    /// Liou 2006 §2.3.2, Figs. 5 and 6 — the whole point of Eq. (30).
    ///
    /// Reverse the stationary-shock data (left = the *subsonic* state, right =
    /// the *supersonic* one). That jump satisfies Rankine–Hugoniot but violates
    /// the entropy condition: it is an expansion shock.
    ///
    /// * Eq. (28) still reproduces the jump's own flux exactly ⇒ the expansion
    ///   shock is a steady discrete solution and **survives** (Fig. 5, left).
    /// * Eq. (30) does **not** ⇒ the jump is not steady and breaks up into the
    ///   smooth expansion of Fig. 6, left.
    ///
    /// And the mechanism is pinned, not just the outcome: for this data
    /// Eq. (28) picks `a_½ = u_L` (so `M_L = 1` exactly, the sonic point where
    /// `M⁺_(4)` reproduces `M`) whereas Eq. (30) picks `a_½ = a*`.
    #[test]
    fn eq30_differs_from_eq28_only_on_the_inverse_shock() {
        let gas = IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        };
        for &mach1 in &[1.5, 2.0, 3.0, 6.0] {
            let (sup, sub) = stationary_shock(gas, 1.2, 1.0e5, mach1, 0.0);

            // (a) Compression ordering: the two forms agree bit-for-bit.
            let f28 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::ExactShock)
                .flux_inline(&sup, &sub, &gas, 0);
            let f30 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::EntropyFix)
                .flux_inline(&sup, &sub, &gas, 0);
            assert_eq!(
                (f28.rho, f28.rho_u, f28.rho_e),
                (f30.rho, f30.rho_u, f30.rho_e),
                "M1={mach1}: Eq. (30)'s sign flip must be inert for a compression shock"
            );

            // (b) Inverse (expansion-shock) ordering.
            let l = sub;
            let r = sup;
            let u_l = l.rho_u / l.rho;
            let u_r = r.rho_u / r.rho;
            let astar = a_star(gas, &l, 0);

            let a28 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::ExactShock)
                .interface_sound_speed(
                    l.rho,
                    r.rho,
                    gas.pressure(&l),
                    gas.pressure(&r),
                    gas.sound_speed(&l),
                    gas.sound_speed(&r),
                    u_l,
                    u_r,
                    a_star_enthalpy(gas, &l, 0),
                    a_star_enthalpy(gas, &r, 0),
                );
            let a30 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::EntropyFix)
                .interface_sound_speed(
                    l.rho,
                    r.rho,
                    gas.pressure(&l),
                    gas.pressure(&r),
                    gas.sound_speed(&l),
                    gas.sound_speed(&r),
                    u_l,
                    u_r,
                    a_star_enthalpy(gas, &l, 0),
                    a_star_enthalpy(gas, &r, 0),
                );
            assert!(
                rel(a28, u_l) <= TIGHT,
                "M1={mach1}: Eq. (28) a_1/2 {a28:e} != u_L {u_l:e}"
            );
            assert!(
                rel(a30, astar) <= TIGHT,
                "M1={mach1}: Eq. (30) a_1/2 {a30:e} != a* {astar:e}"
            );

            let exact = physical_flux_inline(&l, &gas, 0);
            let g28 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::ExactShock)
                .flux_inline(&l, &r, &gas, 0);
            let g30 = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::EntropyFix)
                .flux_inline(&l, &r, &gas, 0);
            assert!(
                rel(g28.rho, exact.rho) <= TIGHT,
                "M1={mach1}: Eq. (28) should PRESERVE the expansion shock, rel {:e}",
                rel(g28.rho, exact.rho)
            );
            assert!(
                rel(g30.rho, exact.rho) > 1e-3,
                "M1={mach1}: Eq. (30) must NOT reproduce the expansion-shock flux, rel {:e}",
                rel(g30.rho, exact.rho)
            );
        }
    }

    /// Normal-frame total enthalpy `H_n = h + u_n²/2`, the argument this file
    /// feeds to Eq. (29).
    fn a_star_enthalpy(gas: IdealGas, u: &ConsVar, dir: usize) -> f64 {
        let p = gas.pressure(u);
        let vel = u.velocity();
        let ht = (u.rho_e + p) / u.rho;
        let vsq = vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2];
        ht - 0.5 * (vsq - vel[dir] * vel[dir])
    }

    /// The direction-splitting reading of Eq. (29), **measured**: with a
    /// tangential velocity present, the exact-shock property of Eq. (28)
    /// survives under the normal-frame enthalpy `H_n` and is lost under the
    /// full `H_t`. This is why `flux_core` passes `H_n`.
    #[test]
    fn eq28_exact_shock_survives_a_tangential_velocity() {
        let gas = IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        };
        let (l, r) = stationary_shock(gas, 1.2, 1.0e5, 3.0, 0.7 * (1.4 * 1.0e5 / 1.2f64).sqrt());
        let exact = physical_flux_inline(&l, &gas, 0);

        // Normal-frame reading — what the flux actually does.
        for ss in [
            InterfaceSoundSpeed::ExactShock,
            InterfaceSoundSpeed::EntropyFix,
        ] {
            let f = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(ss)
                .flux_inline(&l, &r, &gas, 0);
            for (name, g, w) in [
                ("rho", f.rho, exact.rho),
                ("rho_u", f.rho_u, exact.rho_u),
                ("rho_v", f.rho_v, exact.rho_v),
                ("rho_e", f.rho_e, exact.rho_e),
            ] {
                assert!(
                    rel(g, w) <= TIGHT,
                    "{}: {name} {g:e} != exact {w:e} (rel {:e})",
                    ss.key(),
                    rel(g, w)
                );
            }
        }

        // Full-H_t reading, computed here for contrast: a_1/2 moves, so the
        // interface Mach numbers move off the sonic point and the flux is no
        // longer the Rankine-Hugoniot one.
        let ht = |u: &ConsVar| (u.rho_e + gas.pressure(u)) / u.rho;
        let a_half_hn = AusmPlusUp::with_cutoff_mach(1.0)
            .with_sound_speed(InterfaceSoundSpeed::ExactShock)
            .interface_sound_speed(
                l.rho,
                r.rho,
                gas.pressure(&l),
                gas.pressure(&r),
                gas.sound_speed(&l),
                gas.sound_speed(&r),
                l.rho_u / l.rho,
                r.rho_u / r.rho,
                a_star_enthalpy(gas, &l, 0),
                a_star_enthalpy(gas, &r, 0),
            );
        let a_half_ht = AusmPlusUp::with_cutoff_mach(1.0)
            .with_sound_speed(InterfaceSoundSpeed::ExactShock)
            .interface_sound_speed(
                l.rho,
                r.rho,
                gas.pressure(&l),
                gas.pressure(&r),
                gas.sound_speed(&l),
                gas.sound_speed(&r),
                l.rho_u / l.rho,
                r.rho_u / r.rho,
                ht(&l),
                ht(&r),
            );
        assert!(
            rel(a_half_hn, a_half_ht) > 1e-3,
            "the two readings of Eq. (29) must actually differ at u_t != 0 ({a_half_hn:e} vs {a_half_ht:e})"
        );
    }

    /// `γ = ρa²/p`, the identity Eq. (29) is evaluated through.
    #[test]
    fn gamma_is_recovered_from_the_state() {
        for &gamma in &[1.2, 1.4, 1.6667] {
            let gas = IdealGas {
                gamma,
                r_gas: 287.058,
            };
            let u = gas.prim_to_cons(&PrimVar::new(
                0.7,
                310.0,
                -40.0,
                12.0,
                8.1e4,
                8.1e4 / (0.7 * 287.058),
            ));
            let p = gas.pressure(&u);
            let a = gas.sound_speed(&u);
            assert!(
                rel(u.rho * a * a / p, gamma) <= TIGHT,
                "gamma recovery at {gamma}"
            );
            // And Eq. (29) itself, against its own closed form at u_t = 0.
            let h_n =
                (u.rho_e + p) / u.rho - 0.5 * (u.velocity()[1].powi(2) + u.velocity()[2].powi(2));
            let want = (2.0 * (gamma - 1.0) / (gamma + 1.0) * h_n).sqrt();
            assert!(rel(critical_sound_speed(u.rho, p, a, h_n), want) <= TIGHT);
        }
    }

    /// Reproducibility guard: the default is the arithmetic mean, so every
    /// result committed before the flag existed is bit-identical. If this
    /// fails, `examples/bench_ausm_plus_up/` and `examples/bench_carbuncle/`
    /// have silently changed.
    #[test]
    fn default_sound_speed_is_the_arithmetic_mean() {
        assert_eq!(
            AusmPlusUp::default().sound_speed,
            InterfaceSoundSpeed::ArithmeticMean
        );
        assert_eq!(
            AusmPlusUp::with_cutoff_mach(0.3).sound_speed,
            InterfaceSoundSpeed::ArithmeticMean
        );
        let gas = IdealGas::air();
        let (l, r) = stationary_shock(gas, 1.2, 1.0e5, 2.5, 0.0);
        for dir in 0..3 {
            let (ld, rd) = if dir == 0 {
                (l, r)
            } else {
                // Rotate the normal velocity into `dir`.
                let rot = |u: &ConsVar| {
                    let mut c = ConsVar::new(u.rho, 0.0, 0.0, 0.0, u.rho_e);
                    match dir {
                        1 => c.rho_v = u.rho_u,
                        _ => c.rho_w = u.rho_u,
                    }
                    c
                };
                (rot(&l), rot(&r))
            };
            let a = AusmPlusUp::with_cutoff_mach(1.0).flux_inline(&ld, &rd, &gas, dir);
            let b = AusmPlusUp::with_cutoff_mach(1.0)
                .with_sound_speed(InterfaceSoundSpeed::ArithmeticMean)
                .flux_inline(&ld, &rd, &gas, dir);
            assert_eq!(
                (a.rho, a.rho_u, a.rho_v, a.rho_w, a.rho_e),
                (b.rho, b.rho_u, b.rho_v, b.rho_w, b.rho_e),
                "dir {dir}: default is not bit-identical to explicit ArithmeticMean"
            );
        }
    }

    /// `InterfaceSoundSpeed::parse`/`key` round-trip, so a CLI flag or a JSON
    /// record cannot drift from the enum.
    #[test]
    fn sound_speed_key_round_trips() {
        for ss in [
            InterfaceSoundSpeed::ArithmeticMean,
            InterfaceSoundSpeed::ExactShock,
            InterfaceSoundSpeed::EntropyFix,
        ] {
            assert_eq!(InterfaceSoundSpeed::parse(ss.key()), Some(ss));
        }
        assert_eq!(InterfaceSoundSpeed::parse("nonsense"), None);
    }
}
