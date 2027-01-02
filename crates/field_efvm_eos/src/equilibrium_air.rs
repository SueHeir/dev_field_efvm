//! Equilibrium air equation of state using the Srinivasan, Tannehill, and
//! Weilmuenster (1987) curve fits (**NASA RP-1181**).
//!
//! # Primary source
//!
//! S. Srinivasan, J. C. Tannehill, and K. J. Weilmuenster, *Simplified Curve
//! Fits for the Thermodynamic Properties of Equilibrium Air*, **NASA Reference
//! Publication 1181** (August 1987), NTRS `19870016876` (L-16276).
//!
//! - Reference constants (Symbols, pp. 1–2):
//!   `R = 287.06 m²/(s²·K)`, `T₀ = 273.15 K`, `p₀ = 1 atm = 101325.0 N/m²`,
//!   `ρ₀ = p₀ / (R T₀) ≈ 1.292238 kg/m³`.
//! - Valid domain: temperatures up to `25 000 K` and densities
//!   `10⁻⁷ ≤ ρ/ρ₀ ≤ 10³` amagats (`-7.0 ≤ Y ≤ 3.0`), subdivided into three
//!   density regions:
//!   - Region I:   `-7.0 ≤ Y ≤ -4.5` (Tables A1, A4)
//!   - Region II:  `-4.5 < Y ≤ -0.5` (Tables A2, A5)
//!   - Region III: `-0.5 < Y ≤  3.0` (Tables A3, A6)
//! - Pressure `p = p(e, ρ)`: Eqs. (25)–(26) (p. 9), Tables A1–A3 (pp. 27–29).
//! - Speed of sound `a = a(e, ρ)`: Eq. (27) (p. 9) with exact analytical
//!   derivatives Eqs. (A3)–(A6) (p. 26) from Tables A1–A3.
//! - Temperature `T = T(e, ρ)`: Eq. (28) (p. 9), Tables A4–A6 (pp. 30–32),
//!   using `T = p(e, ρ) / (ρ R)` for `Z = log₁₀(p/p₀) - log₁₀(ρ/ρ₀) ≤ 0.25`.
//! - Continuity across density region boundaries `Y = -4.5` and `Y = -0.5`:
//!   linear interpolation across `|Y - (-4.5)| < 2.5e-2` (Eq. A1, p. 26) and
//!   `|Y - (-0.5)| < 5.0e-3` (Eq. A2, p. 26). (Note: the printed first term in
//!   Eqs. A1–A2 of RP-1181 contains a typographical slip repeating the upper
//!   endpoint; true linear interpolation between the lower and upper band
//!   endpoints is used here so `f(Y, Z)` is strictly continuous at both band
//!   edges.)
//!
//! # Positivity and out-of-range behaviour
//!
//! For `ρ <= 0`, `e <= 0`, or non-finite inputs:
//! - `pressure` returns `ρ e (γ̃_low - 1) <= 0` when `ρ > 0` and `e <= 0`, and
//!   `NaN` when `ρ <= 0` or non-finite, so positivity tripwires (`!(p > 0.0)`)
//!   always catch non-physical states without clamping.
//! - `sound_speed` returns `NaN` when `ρ <= 0` or `e <= 0` or `c² <= 0`.
//!
//! For finite positive states outside the tabulated NASA RP-1181 envelope
//! (`Y < -7.0`, `Y > 3.0`, or energies/temperatures above the `25 000 K` fit
//! ceiling):
//! - Density coordinate `Y = log₁₀(ρ/ρ₀)` is clamped to `[-7.0, 3.0]` so
//!   ultra-low-pressure wake expansions (`ρ/ρ₀ < 10⁻⁷`) continue smoothly from
//!   the Region I floor with exact `∂γ̃/∂ln ρ = 0` in `a(ρ, e)`.
//! - Above each region's `25 000 K` fit ceiling (`Z_CEIL_P`, `Z_T_CEIL`), `γ̃`
//!   and compressibility `Z_comp = p / (ρ R T)` are held constant at their
//!   ceiling values (`∂γ̃/∂ln e = 0`), preventing unbounded cubic extrapolation,
//!   negative `γ̃ - 1`, negative `c²`, or `10^(log₁₀ T)` overflow while leaving
//!   the entire tabulated NASA RP-1181 domain (`-7 ≤ Y ≤ 3`, `T ≤ 25 000 K`)
//!   unchanged.
//! - All evaluations are allocation-free pure `f64` arithmetic on `Copy`
//!   types for compatibility with future GPU kernels.

// `!(x > 0.0)` is intentional throughout: `NaN <= 0.0` is false, whereas
// `!(NaN > 0.0)` is true so NaN states are always caught without clamping.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use field_efvm_state::{ConsVar, PrimVar};

use crate::Eos;

/// Gas constant of undissociated air from NASA RP-1181 (Symbols, p. 1)
/// [J/(kg·K)].
pub const R_AIR_RP1181: f64 = 287.06;

/// Reference temperature `T₀` from NASA RP-1181 (Symbols, p. 2: 1 atm and
/// 273.15 K) \[K\].
pub const T0_RP1181: f64 = 273.15;

/// Reference pressure `p₀ = 1 atm` from NASA RP-1181 (Symbols, p. 2) \[Pa\].
pub const P0_RP1181: f64 = 101_325.0;

/// Reference density `ρ₀ = p₀ / (R T₀)` [kg/m³] (1 amagat ≈ 1.292238 kg/m³).
///
/// Using the exact ideal-gas identity `ρ₀ = p₀ / (R T₀)` guarantees that
/// `X - Y = log₁₀(p/p₀) - log₁₀(ρ/ρ₀) = log₁₀(p / (ρ R T₀)) = log₁₀(T / T₀)`
/// identically in the undissociated ideal-gas regime (`Z ≤ 0.25`).
pub const RHO0_RP1181: f64 = P0_RP1181 / (R_AIR_RP1181 * T0_RP1181);

/// Reference internal-energy scale `R T₀` [J/kg] used in `Z = log₁₀(e / (R T₀))`.
pub const E0_RP1181: f64 = R_AIR_RP1181 * T0_RP1181;

const LN10: f64 = std::f64::consts::LN_10;

/// Lower and upper bounds of `Y = log₁₀(ρ/ρ₀)` for the NASA RP-1181 curve fits.
const Y_MIN_RP1181: f64 = -7.0;
const Y_MAX_RP1181: f64 = 3.0;

/// Per-region upper ceiling on `Z = log₁₀(e / (R T₀))` for Tables A1–A3
/// (above the `25 000 K` validity ceiling of NASA RP-1181). Beyond `Z_CEIL_P`,
/// `γ̃(Y, Z)` is held constant at `γ̃(Y, Z_CEIL_P)` with `∂γ̃/∂ln e = 0` so
/// cubic extrapolation never drives `γ̃ <= 1`, `c² <= 0`, or `γ̃ -> ∞`.
const Z_CEIL_P: [f64; 3] = [3.80, 3.40, 2.95];

/// Per-region upper ceiling on `Z_T = log₁₀(p / (ρ R T₀))` for Tables A4–A6
/// (above the `25 000 K` validity ceiling of NASA RP-1181). Beyond `Z_T_CEIL`,
/// compressibility `Z_comp = p / (ρ R T)` is held constant at its ceiling value
/// so `T` scales linearly with `p / (ρ R)` without cubic overflow or bend-over.
const Z_T_CEIL: [f64; 3] = [2.85, 2.65, 2.30];

/// One `Z`-subrange coefficient block for a Grabau-type bicubic fit
/// (Eqs. 26 and 28 of NASA RP-1181).
#[derive(Debug, Clone, Copy)]
struct Patch {
    /// Upper bound of `Z` for this patch (`f64::INFINITY` for the topmost patch).
    z_max: f64,
    /// Sign before `exp(...)` in the Grabau denominator: `+1.0` for `1 + exp`,
    /// `-1.0` for `1 - exp` (used only in Table A1, `0.65 < Z <= 1.50`).
    exp_sign: f64,
    /// Whether the Grabau transition numerator `c[10..20]` is identically zero.
    has_transition: bool,
    /// Coefficients `[c1, c2, ..., c24]` (0-indexed: `c[0]` is `a1`/`b1`).
    c: [f64; 24],
}

impl Patch {
    /// Evaluate `f(Y, Z)` from Eq. (26) or Eq. (28).
    #[inline]
    fn eval(&self, y: f64, z: f64) -> f64 {
        let c = &self.c;
        let y2 = y * y;
        let z2 = z * z;
        let f1 = c[0]
            + c[1] * y
            + c[2] * z
            + c[3] * y * z
            + c[4] * y2
            + c[5] * z2
            + c[6] * y2 * z
            + c[7] * y * z2
            + c[8] * y2 * y
            + c[9] * z2 * z;
        if !self.has_transition {
            return f1;
        }
        let num = c[10]
            + c[11] * y
            + c[12] * z
            + c[13] * y * z
            + c[14] * y2
            + c[15] * z2
            + c[16] * y2 * z
            + c[17] * y * z2
            + c[18] * y2 * y
            + c[19] * z2 * z;
        let arg = c[20] + c[21] * y + c[22] * z + c[23] * y * z;
        let w = grabau_weight(arg, self.exp_sign);
        f1 + num * w
    }

    /// Evaluate `(f(Y, Z), df/dY, df/dZ)` from Eqs. (26), (A4), (A6).
    #[inline]
    fn eval_with_derivs(&self, y: f64, z: f64) -> (f64, f64, f64) {
        let c = &self.c;
        let y2 = y * y;
        let z2 = z * z;
        let f1 = c[0]
            + c[1] * y
            + c[2] * z
            + c[3] * y * z
            + c[4] * y2
            + c[5] * z2
            + c[6] * y2 * z
            + c[7] * y * z2
            + c[8] * y2 * y
            + c[9] * z2 * z;
        let df1_dy = c[1] + c[3] * z + 2.0 * c[4] * y + 2.0 * c[6] * y * z + c[7] * z2 + 3.0 * c[8] * y2;
        let df1_dz = c[2] + c[3] * y + 2.0 * c[5] * z + c[6] * y2 + 2.0 * c[7] * y * z + 3.0 * c[9] * z2;

        if !self.has_transition {
            return (f1, df1_dy, df1_dz);
        }

        let num = c[10]
            + c[11] * y
            + c[12] * z
            + c[13] * y * z
            + c[14] * y2
            + c[15] * z2
            + c[16] * y2 * z
            + c[17] * y * z2
            + c[18] * y2 * y
            + c[19] * z2 * z;
        let dnum_dy = c[11]
            + c[13] * z
            + 2.0 * c[14] * y
            + 2.0 * c[16] * y * z
            + c[17] * z2
            + 3.0 * c[18] * y2;
        let dnum_dz = c[12]
            + c[13] * y
            + 2.0 * c[15] * z
            + c[16] * y2
            + 2.0 * c[17] * y * z
            + 3.0 * c[19] * z2;

        let arg = c[20] + c[21] * y + c[22] * z + c[23] * y * z;
        let darg_dy = c[21] + c[23] * z;
        let darg_dz = c[22] + c[23] * y;

        let (w, dw_darg) = grabau_weight_and_deriv(arg, self.exp_sign);
        let f = f1 + num * w;
        let df_dy = df1_dy + dnum_dy * w + num * dw_darg * darg_dy;
        let df_dz = df1_dz + dnum_dz * w + num * dw_darg * darg_dz;
        (f, df_dy, df_dz)
    }
}

/// Overflow-safe evaluation of `1 / (1 + exp_sign * exp(arg))`.
#[inline]
fn grabau_weight(arg: f64, exp_sign: f64) -> f64 {
    if arg > 500.0 {
        0.0
    } else if arg < -500.0 {
        1.0
    } else {
        1.0 / (1.0 + exp_sign * arg.exp())
    }
}

/// Overflow-safe evaluation of `(w, dw/darg)` for `w = 1 / (1 + exp_sign * exp(arg))`.
#[inline]
fn grabau_weight_and_deriv(arg: f64, exp_sign: f64) -> (f64, f64) {
    if arg > 500.0 {
        (0.0, 0.0)
    } else if arg < -500.0 {
        (1.0, 0.0)
    } else {
        let ex = arg.exp();
        let denom = 1.0 + exp_sign * ex;
        let inv = 1.0 / denom;
        let dw = -exp_sign * ex * inv * inv;
        (inv, dw)
    }
}

// ─── NASA RP-1181 Appendix A Coefficient Tables ──────────────────────────────

/// Table A1 (p. 27): Coefficients for `p = p(e, ρ)` and `a = a(e, ρ)` for
/// `-7.0 ≤ Y ≤ -4.5`.
const TABLE_A1: [Patch; 6] = [
    // Z <= 0.65
    Patch {
        z_max: 0.65,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            1.3965e00, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.65 < Z <= 1.50 (Note: Sign = '-')
    Patch {
        z_max: 1.50,
        exp_sign: -1.0,
        has_transition: true,
        c: [
            1.52792e00,
            -1.26953e-02,
            -6.13514e-01,
            -5.08262e-02,
            -5.49384e-03,
            6.31835e-01,
            4.75120e-05,
            3.34012e-02,
            -3.18468e-04,
            -2.19921e-01,
            -4.96286e01,
            -1.17932e01,
            6.91028e01,
            4.40405e01,
            5.09249e00,
            1.37308e01,
            -1.40326e00,
            -1.78726e01,
            2.08988e-01,
            -1.86943e01,
            24.60452e00,
            -2.0e00,
            -2.093022e01,
            0.0,
        ],
    },
    // 1.50 < Z <= 2.20
    Patch {
        z_max: 2.20,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.70333e01,
            -5.08545e-01,
            2.46299e01,
            4.45617e-01,
            -8.95298e-03,
            -1.10204e01,
            2.29618e-03,
            -9.89727e-02,
            -2.89186e-04,
            1.62903e00,
            1.86797e01,
            5.19662e-01,
            -2.41338e01,
            -4.34837e-01,
            9.16089e-03,
            1.02035e01,
            -1.52082e-03,
            9.70762e-02,
            3.46482e-04,
            -1.3946e00,
            -1.42762e02,
            -1.647088e00,
            7.660312e01,
            8.259346e-01,
        ],
    },
    // 2.20 < Z <= 3.05
    Patch {
        z_max: 3.05,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            2.24374e00,
            1.03073e-01,
            -5.32238e-01,
            -5.59852e-02,
            3.56484e-03,
            -4.80156e-02,
            -1.01359e-04,
            1.06794e-02,
            1.59127e-04,
            3.66035e-02,
            -5.70378e00,
            -3.10056e-01,
            5.01094e00,
            1.80411e-01,
            -9.49361e-03,
            -1.40331e00,
            1.94839e-03,
            -2.79718e-02,
            -2.24908e-04,
            1.20278e-01,
            1.139755e02,
            -4.985467e00,
            -4.223833e01,
            2.009706e00,
        ],
    },
    // 3.05 < Z <= 3.40
    Patch {
        z_max: 3.40,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -0.20807e02,
            0.40197e00,
            0.22591e02,
            -0.25660e00,
            -0.95833e-03,
            -0.77174e01,
            0.23966e-02,
            0.4606e-01,
            0.33671e-03,
            0.878e00,
            -0.21737e03,
            -0.46927e01,
            0.18101e03,
            0.26621e01,
            -0.34759e-01,
            -0.50019e02,
            0.64681e-02,
            -0.38381e00,
            -0.70391e-03,
            0.45795e01,
            0.4544373e03,
            0.1250133e02,
            -0.1376001e03,
            -0.3641774e01,
        ],
    },
    // 3.40 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            -5.22951e01,
            -4.00011e-01,
            4.56439e01,
            2.24484e-01,
            -3.73775e-03,
            -1.29756e01,
            2.43161e-03,
            -2.79517e-02,
            2.24755e-04,
            1.22998e00,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
];

/// Table A2 (p. 28): Coefficients for `p = p(e, ρ)` and `a = a(e, ρ)` for
/// `-4.5 < Y ≤ -0.5`.
const TABLE_A2: [Patch; 5] = [
    // Z <= 0.65
    Patch {
        z_max: 0.65,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            1.398e00, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.65 < Z <= 1.50
    Patch {
        z_max: 1.50,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            1.39123e00,
            -4.08321e-03,
            1.42545e-02,
            1.41769e-02,
            2.57225e-04,
            6.2555e-02,
            6.52912e-04,
            -7.83637e-03,
            8.46912e-05,
            -9.78720e-02,
            5.80955e00,
            -1.82302e-01,
            -9.62396e00,
            1.79619e-01,
            -2.30518e-02,
            5.27047e00,
            1.1872e-02,
            -3.65507e-02,
            -3.35499e-04,
            -9.19897e-01,
            14.2e00,
            0.0,
            -1.00e01,
            0.0,
        ],
    },
    // 1.50 < Z <= 2.22
    Patch {
        z_max: 2.22,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.20784e00,
            -2.57909e-01,
            5.02307e00,
            2.87201e-01,
            -9.95577e-03,
            -3.20619e00,
            5.23524e-03,
            -7.50405e-02,
            -1.45574e-04,
            6.51564e-01,
            -6.62841e00,
            2.77112e-02,
            7.30762e00,
            -7.6823e-02,
            7.19421e-03,
            -2.33161e00,
            -3.62463e-03,
            3.04767e-02,
            1.62777e-04,
            1.66856e-01,
            1.255324e02,
            2.015335e00,
            -6.390747e01,
            -6.515225e-01,
        ],
    },
    // 2.22 < Z <= 2.95
    Patch {
        z_max: 2.95,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -2.26460e00,
            -7.82263e-02,
            4.90497e00,
            7.18096e-02,
            -3.06443e-03,
            -2.24750e00,
            1.74209e-03,
            -1.31641e-02,
            2.84214e-05,
            3.33658e-01,
            -1.47904e01,
            -1.76627e-01,
            1.35036e01,
            8.77280e-02,
            -2.13327e-03,
            -3.95372e00,
            7.15487e-04,
            -8.96151e-03,
            7.30928e-05,
            3.63229e-01,
            1.788542e02,
            6.317894e00,
            -6.756741e01,
            -2.46006e00,
        ],
    },
    // 2.95 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.66904e01,
            -2.58318e-01,
            1.78350e01,
            1.54898e-01,
            -9.71263e-03,
            -5.94108e00,
            3.97740e-03,
            -2.01335e-02,
            9.04300e-05,
            6.60432e-01,
            8.54690e01,
            1.17554e01,
            -7.21760e01,
            -7.15723e00,
            -4.16150e-02,
            2.01758e01,
            1.38147e-02,
            1.08990e00,
            5.45184e-04,
            -1.86438e00,
            2.883262e02,
            1.248536e01,
            -8.816985e01,
            -3.720309e00,
        ],
    },
];

/// Table A3 (p. 29): Coefficients for `p = p(e, ρ)` and `a = a(e, ρ)` for
/// `-0.5 < Y ≤ 3.0`.
const TABLE_A3: [Patch; 4] = [
    // Z <= 0.65
    Patch {
        z_max: 0.65,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            1.3988e00, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.65 < Z <= 1.70
    Patch {
        z_max: 1.70,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            1.37062e00,
            1.29673e-02,
            1.11418e-01,
            -3.26912e-02,
            1.06869e-03,
            -1.06133e-01,
            -2.00286e-03,
            1.90251e-02,
            2.38305e-04,
            3.02210e-03,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 1.70 < Z <= 2.35
    Patch {
        z_max: 2.35,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            3.43846e-02,
            -2.33584e-01,
            2.85574e00,
            2.59787e-01,
            -10.89927e-03,
            -1.94785e00,
            4.23659e-03,
            -6.73865e-02,
            3.85712e-04,
            4.08518e-01,
            -4.20569e00,
            1.33139e-01,
            4.51236e00,
            -1.66341e-01,
            1.67787e-03,
            -1.35516e00,
            -1.10022e-03,
            4.91716e-02,
            3.06676e-04,
            7.52509e-02,
            1.757042e02,
            -2.163278e00,
            -8.833702e01,
            1.897543e00,
        ],
    },
    // 2.35 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.70633e00,
            -1.48403e-01,
            4.23104e00,
            1.37290e-01,
            -9.10934e-03,
            -1.97292e00,
            3.85707e-03,
            -2.81830e-02,
            2.69026e-04,
            2.95882e-01,
            3.41580e01,
            -1.89972e01,
            -4.0858e01,
            1.30321e01,
            -8.01272e-01,
            1.60826e01,
            2.75121e-01,
            -2.23386e00,
            -1.77969e-04,
            -2.08853e00,
            2.561323e02,
            1.737089e02,
            -9.05889e01,
            -5.838803e01,
        ],
    },
];

/// Table A4 (p. 30): Coefficients for `T = T(e, ρ)` for `-7.0 ≤ Y ≤ -4.5`.
/// For `Z = log₁₀(p/p₀) - Y ≤ 0.25`, `T = p(e, ρ) / (ρ R)`.
const TABLE_A4: [Patch; 4] = [
    // 0.25 < Z <= 0.95
    Patch {
        z_max: 0.95,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            1.44824e-01,
            1.36744e-02,
            1.17099e-01,
            -8.22299e-02,
            -6.75303e-04,
            1.3937e00,
            -1.47314e-03,
            6.83066e-02,
            -7.90851e-05,
            -6.65673e-01,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.95 < Z <= 1.40
    Patch {
        z_max: 1.40,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -9.325e00,
            -9.32017e-01,
            2.57176e01,
            1.61292e00,
            -3.00242e-02,
            -2.1662e01,
            2.62959e-02,
            -6.81431e-01,
            -2.77651e-04,
            6.26962e00,
            -3.38534e00,
            1.82594e-01,
            1.84928e-01,
            -7.01109e-01,
            1.10150e-02,
            5.4702e00,
            -1.60570e-02,
            4.11624e-01,
            1.57701e-05,
            -2.81498e00,
            -3.887015e01,
            -2.908228e01,
            4.070557e01,
            2.682347e01,
        ],
    },
    // 1.40 < Z <= 1.95
    Patch {
        z_max: 1.95,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.93082e01,
            -1.54557e00,
            3.69035e01,
            1.92214e00,
            -3.59027e-02,
            -2.20440e01,
            2.31827e-02,
            -5.80935e-01,
            -2.01327e-04,
            4.43367e00,
            -3.83069e00,
            1.32864e-01,
            -3.91902e00,
            -6.79564e-01,
            6.06341e-04,
            7.24632e00,
            -8.12997e-03,
            3.15461e-01,
            -1.61012e-04,
            -2.17879e00,
            2.08e01,
            -2.56e01,
            1.0e00,
            1.80e01,
        ],
    },
    // 1.95 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -2.59721e01,
            -1.77419e00,
            3.62495e01,
            1.55383e00,
            -4.51359e-02,
            -1.59988e01,
            2.43648e-02,
            -3.17807e-01,
            1.2804e-04,
            2.40584e00,
            -1.81433e01,
            1.54896e-01,
            1.26582e01,
            -3.66275e-01,
            3.24496e-02,
            -1.41759e00,
            -1.66385e-02,
            1.11241e-01,
            3.02177e-04,
            -3.10983e-01,
            1.115884e02,
            -6.452606e00,
            -5.337863e01,
            2.026986e00,
        ],
    },
];

/// Table A5 (p. 31): Coefficients for `T = T(e, ρ)` for `-4.5 < Y ≤ -0.5`.
/// For `Z = log₁₀(p/p₀) - Y ≤ 0.25`, `T = p(e, ρ) / (ρ R)`.
const TABLE_A5: [Patch; 4] = [
    // 0.25 < Z <= 0.95
    Patch {
        z_max: 0.95,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            2.94996e-02,
            7.24997e-03,
            7.81783e-01,
            // Erratum in NASA RP-1181 Table A5 (p. 31): printed as -3.27402E-01,
            // which gives 16227 K at (Y=-3, Z=0.95); -3.27402E-02 reproduces
            // Table 12 (p. 24) to <0.01% (2346.7 vs 2347 K, 2399.8 vs 2400 K).
            -3.27402e-02,
            3.23357e-04,
            3.95198e-01,
            -9.69989e-04,
            2.92926e-02,
            -8.9324e-06,
            -2.12182e-01,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.95 < Z <= 1.40
    Patch {
        z_max: 1.40,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -5.53324e00,
            -3.53749e-01,
            1.63638e01,
            5.87547e-01,
            -1.16081e-02,
            -1.41239e01,
            7.99571e-03,
            -2.35146e-01,
            -2.79316e-04,
            4.28891e00,
            9.07979e00,
            1.01308e00,
            -2.29428e01,
            -1.52122e00,
            3.78390e-02,
            1.95657e01,
            -2.63115e-02,
            5.73839e-01,
            5.46402e-04,
            -5.63057e00,
            7.619803e01,
            -1.501155e01,
            -6.770845e01,
            1.273147e01,
        ],
    },
    // 1.40 < Z <= 2.00
    Patch {
        z_max: 2.00,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.13598e01,
            -1.02049e00,
            2.22793e01,
            1.24038e00,
            -3.10771e-02,
            -1.31512e01,
            1.92551e-02,
            -3.62875e-01,
            -2.69140e-04,
            2.64544e00,
            8.72852e00,
            1.27564e00,
            -1.79172e01,
            -1.52051e00,
            4.91264e-02,
            1.16719e01,
            -2.81731e-02,
            // Erratum in NASA RP-1181 Table A5 (p. 31): printed as 4.5413E-01
            // (5 digits, dropped leading '4'), giving 8795 K at (Y=-3, Z=2.0);
            // 4.45413E-01 reproduces Table 12 (p. 24) to <0.01% across all of
            // Region II (11190.5 vs 11190, 11957.9 vs 11958, 12701.0 vs 12702 K).
            4.45413e-01,
            5.23383e-04,
            -2.45584e00,
            1.84792e02,
            9.583443e00,
            -1.020835e02,
            -4.166727e00,
        ],
    },
    // 2.00 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.76079e01,
            -1.26579e00,
            2.48544e01,
            1.09442e00,
            -3.65534e-02,
            -1.08166e01,
            1.54346e-02,
            -2.27803e-01,
            -4.59822e-04,
            1.60641e00,
            2.60669e01,
            2.31791e00,
            -3.22433e01,
            -1.82645e00,
            4.94621e-02,
            1.33829e01,
            -1.85542e-02,
            3.59744e-01,
            5.04815e-04,
            -1.86517e00,
            3.093755e02,
            1.875018e01,
            -1.375004e02,
            -8.333418e00,
        ],
    },
];

/// Table A6 (p. 32): Coefficients for `T = T(e, ρ)` for `-0.5 < Y ≤ 3.0`.
/// For `Z = log₁₀(p/p₀) - Y ≤ 0.25`, `T = p(e, ρ) / (ρ R)`.
const TABLE_A6: [Patch; 3] = [
    // 0.25 < Z <= 0.95
    Patch {
        z_max: 0.95,
        exp_sign: 1.0,
        has_transition: false,
        c: [
            -2.94081e-03,
            5.73915e-04,
            9.88883e-01,
            -3.71241e-03,
            1.12387e-04,
            2.86656e-02,
            -3.76528e-04,
            4.56059e-03,
            1.76192e-05,
            -1.99498e-02,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0,
        ],
    },
    // 0.95 < Z <= 1.45
    Patch {
        z_max: 1.45,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            1.32396e00,
            8.52771e-02,
            -3.24257e00,
            -2.00937e-01,
            5.68146e-03,
            4.53823e00,
            -6.85856e-03,
            1.18123e-01,
            1.98366e-04,
            -1.6246e00,
            -5.26673e-01,
            -1.58691e-01,
            2.61600e00,
            3.16356e-01,
            -1.90755e-02,
            -3.3793e00,
            1.70124e-02,
            -1.52212e-01,
            -5.58398e-04,
            1.30757e00,
            1.442206e02,
            -2.544727e01,
            -1.277055e02,
            2.236647e01,
        ],
    },
    // 1.45 < Z
    Patch {
        z_max: f64::INFINITY,
        exp_sign: 1.0,
        has_transition: true,
        c: [
            -1.60643e00,
            -5.07368e-02,
            3.95872e00,
            3.69383e-02,
            -1.59378e-03,
            -1.71201e00,
            1.06057e-03,
            9.25124e-03,
            6.53278e-05,
            2.71039e-01,
            1.80476e01,
            1.62964e00,
            -2.73124e01,
            -1.57430e00,
            5.85277e-02,
            1.36342e01,
            -2.77313e-02,
            3.70714e-01,
            1.16146e-03,
            -2.23787e00,
            1.292515e02,
            1.360552e00,
            -7.07482e01,
            1.360532e00,
        ],
    },
];

/// Select the patch in a table for a given `z`.
#[inline]
fn select_patch(table: &[Patch], z: f64) -> &Patch {
    for p in table {
        if z <= p.z_max {
            return p;
        }
    }
    table.last().unwrap()
}

/// Evaluate `γ̃(Y, Z)` in a specific density region (without boundary blending), with the piece of the fit
/// that holds at `z_piece`.
#[inline]
fn gamma_tilde_region(region: usize, y: f64, z: f64, z_piece: f64) -> f64 {
    let table: &[Patch] = match region {
        0 => &TABLE_A1,
        1 => &TABLE_A2,
        _ => &TABLE_A3,
    };
    let z_eff = z.min(Z_CEIL_P[region]);
    select_patch(table, z_piece).eval(y, z_eff)
}

/// Evaluate `a² / e` from Eq. (27) and Eqs. (A3)–(A6) in a specific density region.
///
/// When `y_clamped` is true (`Y < -7.0` or `Y > 3.0`) or `z > Z_CEIL_P[region]`,
/// the corresponding clamped-coordinate derivative is zero so `a² = (∂p/∂ρ)_s`
/// remains thermodynamically consistent with `p(ρ, e)`.
#[inline]
fn sound_speed_sq_over_e_region(region: usize, y: f64, z: f64, y_clamped: bool) -> f64 {
    let table: &[Patch] = match region {
        0 => &TABLE_A1,
        1 => &TABLE_A2,
        _ => &TABLE_A3,
    };
    let z_ceil = Z_CEIL_P[region];
    let z_clamped = z > z_ceil;
    let z_eff = if z_clamped { z_ceil } else { z };
    let (gt, dgt_dy, dgt_dz) = select_patch(table, z_eff).eval_with_derivs(y, z_eff);
    let dgt_dln_rho = if y_clamped { 0.0 } else { dgt_dy / LN10 };
    let dgt_dln_e = if z_clamped { 0.0 } else { dgt_dz / LN10 };
    (gt - 1.0) * (gt + dgt_dln_e) + dgt_dln_rho
}

/// Evaluate `log₁₀(T / T₀)` in a specific density region from Tables A4–A6.
/// Caller handles `z_t <= 0.25` via `T = p / (ρ R)`. The piece of the fit is that at `z_piece`.
#[inline]
fn log10_t_ratio_region(region: usize, y: f64, z_t: f64, z_piece: f64) -> f64 {
    let table: &[Patch] = match region {
        0 => &TABLE_A4,
        1 => &TABLE_A5,
        _ => &TABLE_A6,
    };
    select_patch(table, z_piece).eval(y, z_t)
}

/// Apply NASA RP-1181 Eqs. (A1)–(A2) linear interpolation across the density
/// region boundaries `Y = -4.5` (`±0.025`) and `Y = -0.5` (`±0.005`).
#[inline]
fn eval_with_y_blend(y_raw: f64, eval_reg: impl Fn(usize, f64) -> f64) -> f64 {
    let y = y_raw.clamp(Y_MIN_RP1181, Y_MAX_RP1181);
    if (y - (-4.5)).abs() < 2.5e-2 {
        let f_lo = eval_reg(0, -4.525);
        let f_hi = eval_reg(1, -4.475);
        let t = (y + 4.525) / 0.05;
        f_lo + (f_hi - f_lo) * t
    } else if (y - (-0.5)).abs() < 5.0e-3 {
        let f_lo = eval_reg(1, -0.505);
        let f_hi = eval_reg(2, -0.495);
        let t = (y + 0.505) / 0.01;
        f_lo + (f_hi - f_lo) * t
    } else if y <= -4.5 {
        eval_reg(0, y)
    } else if y <= -0.5 {
        eval_reg(1, y)
    } else {
        eval_reg(2, y)
    }
}

/// Equilibrium air equation of state (Srinivasan, Tannehill & Weilmuenster
/// 1987, **NASA RP-1181**).
///
/// Captures vibrational excitation, O₂/N₂ chemical dissociation, and
/// high-temperature ionization of air in local thermodynamic and chemical
/// equilibrium over `10⁻⁷ ≤ ρ/ρ₀ ≤ 10³` and `T ≤ 25 000 K`.
#[derive(Debug, Clone, Copy, Default)]
pub struct EquilibriumAir;

impl EquilibriumAir {
    /// Construct the NASA RP-1181 equilibrium-air EOS.
    #[inline]
    pub fn air() -> Self {
        Self
    }

    /// Low-energy (`Z ≤ 0.65`) effective `γ̃ = h/e` for density `ρ`.
    #[inline]
    fn gamma_tilde_low(y: f64) -> f64 {
        eval_with_y_blend(y, |reg, yy| gamma_tilde_region(reg, yy, 0.0, 0.0))
    }

    /// Effective ratio `γ̃ = h/e = 1 + p/(ρ e)` from NASA RP-1181 Eq. (26) and
    /// Tables A1–A3, with Eqs. (A1)–(A2) blending across `Y = -4.5, -0.5`.
    #[inline]
    pub fn gamma_tilde(&self, rho: f64, e: f64) -> f64 {
        self.gamma_tilde_in_piece(rho, e, None)
    }

    /// [`Self::gamma_tilde`] with the piece of the fit that holds at `z_piece`, or at `e` itself.
    #[inline]
    fn gamma_tilde_in_piece(&self, rho: f64, e: f64, z_piece: Option<f64>) -> f64 {
        if !(rho > 0.0) || !rho.is_finite() || !e.is_finite() {
            return f64::NAN;
        }
        let y = (rho / RHO0_RP1181).log10();
        if e <= 0.0 {
            return Self::gamma_tilde_low(y);
        }
        let z = (e / E0_RP1181).log10();
        eval_with_y_blend(y, |reg, yy| gamma_tilde_region(reg, yy, z, z_piece.unwrap_or(z)))
    }

    /// Static pressure `p(ρ, e) = ρ e (γ̃ - 1)` \[Pa\] (NASA RP-1181 Eq. 25).
    ///
    /// Returns `<= 0` when `e <= 0` (at `ρ > 0`) and `NaN` when `ρ <= 0` or
    /// non-finite, preserving positivity tripwire semantics without clamping.
    #[inline]
    pub fn pressure_from_rho_e(&self, rho: f64, e: f64) -> f64 {
        if !(rho > 0.0) || !rho.is_finite() || !e.is_finite() {
            return f64::NAN;
        }
        let gt = self.gamma_tilde(rho, e);
        rho * e * (gt - 1.0)
    }

    /// Equilibrium speed of sound `a(ρ, e)` [m/s] (NASA RP-1181 Eq. 27 and
    /// Eqs. A3–A6, with Eqs. A1–A2 density-boundary blending).
    #[inline]
    pub fn sound_speed_from_rho_e(&self, rho: f64, e: f64) -> f64 {
        if !(rho > 0.0 && e > 0.0 && rho.is_finite() && e.is_finite()) {
            return f64::NAN;
        }
        let y_raw = (rho / RHO0_RP1181).log10();
        let y_clamped = !(Y_MIN_RP1181..=Y_MAX_RP1181).contains(&y_raw);
        let z = (e / E0_RP1181).log10();
        eval_with_y_blend(y_raw, |reg, yy| {
            let c2_over_e = sound_speed_sq_over_e_region(reg, yy, z, y_clamped);
            if c2_over_e > 0.0 {
                (e * c2_over_e).sqrt()
            } else {
                f64::NAN
            }
        })
    }

    /// Static temperature `T(ρ, e)` \[K\] (NASA RP-1181 Eq. 28 and Tables A4–A6).
    ///
    /// First computes `p = p(ρ, e)`, then evaluates `T` from
    /// `Y = log₁₀(ρ/ρ₀)` and `Z_T = log₁₀(p/p₀) - Y`. For `Z_T ≤ 0.25`, uses
    /// `T = p / (ρ R)`.
    #[inline]
    pub fn temperature_from_rho_e(&self, rho: f64, e: f64) -> f64 {
        if !(rho > 0.0) || !rho.is_finite() || !e.is_finite() {
            return f64::NAN;
        }
        let p = self.pressure_from_rho_e(rho, e);
        if !(p > 0.0) {
            return p / (rho * R_AIR_RP1181);
        }
        self.temperature_from_p_rho_internal(p, rho)
    }

    /// Evaluate `T(e, ρ)` given `p = p(e, ρ)` and `ρ` (Eq. 28, Tables A4–A6).
    #[inline]
    fn temperature_from_p_rho_internal(&self, p: f64, rho: f64) -> f64 {
        if !(p > 0.0 && rho > 0.0 && p.is_finite() && rho.is_finite()) {
            return f64::NAN;
        }
        self.temperature_in_piece(p, rho, None)
    }

    /// The temperature with the piece of the fit that holds at `z_piece`, or at `p` and `rho` themselves.
    #[inline]
    fn temperature_in_piece(&self, p: f64, rho: f64, z_piece: Option<f64>) -> f64 {
        let t_ideal = p / (rho * R_AIR_RP1181);
        if !t_ideal.is_finite() {
            return f64::NAN;
        }
        let z_t = (t_ideal / T0_RP1181).log10();
        let z_piece = z_piece.unwrap_or(z_t);
        if z_piece <= 0.25 {
            return t_ideal;
        }
        let y = (rho / RHO0_RP1181).log10();
        eval_with_y_blend(y, |reg, yy| {
            let z_t_ceil = Z_T_CEIL[reg];
            if z_t <= z_t_ceil {
                let log_t = log10_t_ratio_region(reg, yy, z_t, z_piece);
                T0_RP1181 * 10.0_f64.powf(log_t)
            } else {
                // Constant-compressibility continuation above the 25 000 K fit
                // ceiling: Z_comp = p / (rho R T) is held at Z_comp(Y, z_t_ceil),
                // so T scales linearly with t_ideal without cubic overflow.
                let log_t_ceil = log10_t_ratio_region(reg, yy, z_t_ceil, z_piece);
                let z_comp_ceil = 10.0_f64.powf(z_t_ceil - log_t_ceil);
                t_ideal / z_comp_ceil
            }
        })
    }

    /// Invert `p(ρ, e) = p_target` for specific internal energy `e` [J/kg] at
    /// fixed density `ρ` [kg/m³].
    ///
    /// Uses safeguarded secant/bisection (with exact closed form in the
    /// low-energy ideal-gas regime `Z ≤ 0.65`) to guarantee `1e-13` relative
    /// round-trip accuracy between `prim_to_cons` and `cons_to_prim`.
    pub fn internal_energy_from_p_rho(&self, p_target: f64, rho: f64) -> f64 {
        if !(rho > 0.0) || !rho.is_finite() || !p_target.is_finite() {
            return f64::NAN;
        }
        let y = (rho / RHO0_RP1181).log10();
        let gt_low = Self::gamma_tilde_low(y);
        if p_target <= 0.0 {
            return p_target / (rho * (gt_low - 1.0));
        }

        // Exact closed-form check in the Z <= 0.65 constant-gamma_tilde regime.
        let e_ideal = p_target / (rho * (gt_low - 1.0));
        if !e_ideal.is_finite() {
            return f64::NAN;
        }
        if (e_ideal / E0_RP1181).log10() <= 0.65 {
            return e_ideal;
        }

        // Bracket [lo, hi] where p(rho, lo) <= p_target <= p(rho, hi).
        // Across the entire NASA RP-1181 domain (and above Z_CEIL_P where
        // gamma_tilde is held constant), 1.07 <= gamma_tilde <= 1.45, so
        // e_ideal = p / (rho * (gt_low - 1)) is already within a factor of ~6
        // of the true root.
        let mut lo = (0.7 * e_ideal).max(1e-6 * E0_RP1181);
        let mut hi = (1.5 * e_ideal).max(2.0 * E0_RP1181);
        let lo_floor = (1e-12 * e_ideal).min(1e-12);
        let hi_ceil = 100.0 * e_ideal.max(E0_RP1181);
        while self.pressure_from_rho_e(rho, lo) > p_target && lo > lo_floor {
            lo *= 0.5;
        }
        while self.pressure_from_rho_e(rho, hi) < p_target && hi < hi_ceil {
            hi *= 1.5;
        }

        let mut f_lo = self.pressure_from_rho_e(rho, lo) - p_target;
        let mut f_hi = self.pressure_from_rho_e(rho, hi) - p_target;
        if f_lo.abs() <= 1e-13 * p_target {
            return lo;
        }
        if f_hi.abs() <= 1e-13 * p_target {
            return hi;
        }

        // Safeguarded regula-falsi / bisection hybrid (robust even across
        // small C0 curve-fit steps at Z patch boundaries).
        let mut e_best = 0.5 * (lo + hi);
        for iter in 0..80 {
            let e_try = if iter % 3 != 2 && (f_hi - f_lo).abs() > 0.0 {
                let sec = lo - f_lo * (hi - lo) / (f_hi - f_lo);
                if sec > lo + 0.05 * (hi - lo) && sec < hi - 0.05 * (hi - lo) {
                    sec
                } else {
                    0.5 * (lo + hi)
                }
            } else {
                0.5 * (lo + hi)
            };
            let f = self.pressure_from_rho_e(rho, e_try) - p_target;
            e_best = e_try;
            if f.abs() <= 1e-13 * p_target || (hi - lo) <= 1e-13 * e_try.max(1.0) {
                return e_try;
            }
            if f < 0.0 {
                lo = e_try;
                f_lo = f;
            } else {
                hi = e_try;
                f_hi = f;
            }
        }
        e_best
    }

    /// Invert `(p, T)` for equilibrium density `ρ(p, T)` [kg/m³].
    ///
    /// At fixed pressure `p`, `T(p, ρ)` is strictly decreasing in `ρ` (higher
    /// density at fixed pressure means lower temperature), so bracketed
    /// bisection/secant converges uniquely to `1e-12` relative accuracy.
    pub fn density_from_p_t_eq(&self, p: f64, t_target: f64) -> f64 {
        if !(p > 0.0 && t_target > 0.0 && p.is_finite() && t_target.is_finite()) {
            return f64::NAN;
        }
        let rho_ideal = p / (R_AIR_RP1181 * t_target);
        if !(rho_ideal > 0.0) || !rho_ideal.is_finite() {
            return f64::NAN;
        }
        // Check ideal-gas regime Z_T <= 0.25 (T <= 485.8 K).
        let z_t_ideal = (t_target / T0_RP1181).log10();
        if z_t_ideal <= 0.25 {
            return rho_ideal;
        }

        // At dissociation/ionization, compressibility Z_comp = p/(rho R T) >= 1,
        // so rho <= rho_ideal. Bracket relative to rho_ideal so ultra-low-pressure
        // wake states (p << 1 Pa, rho/rho0 << 1e-7) are never clipped by an
        // absolute density floor.
        let mut lo = 0.1 * rho_ideal;
        let mut hi = 1.5 * rho_ideal;
        let lo_floor = (1e-6 * rho_ideal).max(f64::MIN_POSITIVE * 16.0);
        let hi_ceil = (1e4 * rho_ideal).max(1e4 * RHO0_RP1181);
        // T(p, rho) decreases as rho increases: T(lo) > t_target > T(hi).
        while self.temperature_from_p_rho_internal(p, lo) < t_target && lo > lo_floor {
            lo *= 0.25;
        }
        while self.temperature_from_p_rho_internal(p, hi) > t_target && hi < hi_ceil {
            hi *= 4.0;
        }

        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let t_mid = self.temperature_from_p_rho_internal(p, mid);
            if (t_mid - t_target).abs() <= 1e-12 * t_target || (hi - lo) <= 1e-13 * mid {
                return mid;
            }
            if t_mid > t_target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Equilibrium specific enthalpy `h(ρ, e) = e + p(ρ, e)/ρ = γ̃ e` [J/kg].
    #[inline]
    pub fn enthalpy_from_rho_e(&self, rho: f64, e: f64) -> f64 {
        e * self.gamma_tilde(rho, e)
    }

    /// Local isentropic exponent `γ_s = ρ a² / p` at `(ρ, e)`.
    #[inline]
    pub fn gamma_isentropic(&self, rho: f64, e: f64) -> f64 {
        let p = self.pressure_from_rho_e(rho, e);
        let a = self.sound_speed_from_rho_e(rho, e);
        if p > 0.0 && a.is_finite() {
            rho * a * a / p
        } else {
            1.4
        }
    }

    /// Equilibrium isobaric specific heat `c_p(ρ, e) = (∂h/∂T)_p` [J/(kg·K)],
    /// computed via central finite differences at fixed `(ρ, e)` using the
    /// exact thermodynamic identity:
    ///
    /// ```text
    /// (∂ρ/∂e)_p = -(∂p/∂e)_ρ / (∂p/∂ρ)_e
    /// (∂h/∂e)_p = 1 - (p / ρ²) (∂ρ/∂e)_p
    /// (∂T/∂e)_p = (∂T/∂e)_ρ + (∂T/∂ρ)_e (∂ρ/∂e)_p
    /// c_p       = (∂h/∂e)_p / (∂T/∂e)_p
    /// ```
    ///
    /// The published fits consist of pieces in `Z`, with steps of up to about 1 % in `p` and `T` where they
    /// join (NASA RP-1181, Tables 10–12). All differences use the pieces that hold at `(ρ, e)`, so no step
    /// enters them. `c_p` itself still changes there, as the slopes of the fits do: by up to about 30 % from
    /// 8 Pa to 1 MPa, but by a factor of almost 7 at 0.08 Pa near 1900 K and of 2.5 at 7 to 8 MPa near 19 000 K.
    ///
    /// In the two narrow bands where the density ranges are blended (Eqs. A1–A2, around 4.1e-5 and 0.409 kg/m³)
    /// `c_p` is the true slope of the blended fits, and not physical: the blend takes the whole difference
    /// between two fits within 12 % or 2.3 % of density. At 2200 to 2300 K in the upper band it is about 600
    /// instead of 1500 J/(kg K). The source gives no `c_p`, so none is prescribed there.
    pub fn cp_from_rho_e(&self, rho: f64, e: f64) -> f64 {
        if !(rho > 0.0 && e > 0.0 && rho.is_finite() && e.is_finite()) {
            return 1.4 * R_AIR_RP1181 / 0.4;
        }
        // In the low-energy ideal-gas regime, use exact constant c_p.
        let z = (e / E0_RP1181).log10();
        if z <= 0.64 {
            let gt = self.gamma_tilde(rho, e);
            return gt * R_AIR_RP1181 / (gt - 1.0);
        }

        let eps = 1e-4;
        let de = eps * e;
        let drho = eps * rho;

        let p = self.pressure_from_rho_e(rho, e);
        let z_t = (p / (rho * R_AIR_RP1181) / T0_RP1181).log10();
        let pressure = |rho: f64, e: f64| rho * e * (self.gamma_tilde_in_piece(rho, e, Some(z)) - 1.0);
        let temperature = |rho: f64, e: f64| self.temperature_in_piece(pressure(rho, e), rho, Some(z_t));
        let dp_de = (pressure(rho, e + de) - pressure(rho, e - de)) / (2.0 * de);
        let dp_drho = (pressure(rho + drho, e) - pressure(rho - drho, e)) / (2.0 * drho);
        let dt_de = (temperature(rho, e + de) - temperature(rho, e - de)) / (2.0 * de);
        let dt_drho = (temperature(rho + drho, e) - temperature(rho - drho, e)) / (2.0 * drho);

        if dp_drho.abs() <= 1e-30 || !dp_drho.is_finite() {
            return 1.4 * R_AIR_RP1181 / 0.4;
        }
        let drho_de_p = -dp_de / dp_drho;
        let dh_de_p = 1.0 - (p / (rho * rho)) * drho_de_p;
        let dt_de_p = dt_de + dt_drho * drho_de_p;

        if dt_de_p > 0.0 && dh_de_p > 0.0 && (dh_de_p / dt_de_p).is_finite() {
            // The upper limit also cuts off real values: the ionization of nitrogen near 8500 K gives about
            // 57 000 J/(kg K). It acts at about 0.7 to 56 Pa above 7300 K.
            (dh_de_p / dt_de_p).clamp(500.0, 5.0e4)
        } else {
            let gt = self.gamma_tilde(rho, e);
            (gt * R_AIR_RP1181 / (gt - 1.0).max(0.05)).clamp(500.0, 5.0e4)
        }
    }

    /// Compressibility factor `Z_comp = p / (ρ R T)` at `(ρ, e)`.
    ///
    /// Equals `1.0` for undissociated air, rises toward `~2.0` under full
    /// O₂/N₂ dissociation, and `> 2.0` under ionization.
    #[inline]
    pub fn compressibility(&self, rho: f64, e: f64) -> f64 {
        let p = self.pressure_from_rho_e(rho, e);
        let t = self.temperature_from_rho_e(rho, e);
        p / (rho * R_AIR_RP1181 * t)
    }
}

impl Eos for EquilibriumAir {
    fn cons_to_prim(&self, u: &ConsVar) -> PrimVar {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return PrimVar::new(u.rho, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
        }
        let inv_rho = 1.0 / u.rho;
        let vel_u = u.rho_u * inv_rho;
        let vel_v = u.rho_v * inv_rho;
        let vel_w = u.rho_w * inv_rho;
        let ke = 0.5 * u.rho * (vel_u * vel_u + vel_v * vel_v + vel_w * vel_w);
        let e = (u.rho_e - ke) * inv_rho;
        let p = self.pressure_from_rho_e(u.rho, e);
        let t = if p > 0.0 {
            self.temperature_from_p_rho_internal(p, u.rho)
        } else {
            p * inv_rho / R_AIR_RP1181
        };
        PrimVar::new(u.rho, vel_u, vel_v, vel_w, p, t)
    }

    fn prim_to_cons(&self, p: &PrimVar) -> ConsVar {
        let ke = 0.5 * p.rho * (p.u * p.u + p.v * p.v + p.w * p.w);
        let e = self.internal_energy_from_p_rho(p.p, p.rho);
        let rho_e = p.rho * e + ke;
        ConsVar::new(p.rho, p.rho * p.u, p.rho * p.v, p.rho * p.w, rho_e)
    }

    fn pressure(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return f64::NAN;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        self.pressure_from_rho_e(u.rho, e)
    }

    fn sound_speed(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return f64::NAN;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        self.sound_speed_from_rho_e(u.rho, e)
    }

    #[inline]
    fn r_gas(&self) -> f64 {
        R_AIR_RP1181
    }

    /// Reference 1-atm isobaric specific heat `c_p(T, p = 1 atm)` [J/(kg·K)].
    ///
    /// For state-dependent equilibrium `c_p(ρ, e)`, callers in the solver use
    /// [`Eos::cp_state`].
    fn cp(&self, t: f64) -> f64 {
        if !(t > 0.0) || !t.is_finite() {
            return f64::NAN;
        }
        let rho = self.density_from_p_t_eq(P0_RP1181, t);
        let e = self.internal_energy_from_p_rho(P0_RP1181, rho);
        self.cp_from_rho_e(rho, e)
    }

    /// Reference 1-atm specific enthalpy `h(T, p = 1 atm)` [J/kg].
    fn enthalpy(&self, t: f64) -> f64 {
        if !(t > 0.0) || !t.is_finite() {
            return f64::NAN;
        }
        let rho = self.density_from_p_t_eq(P0_RP1181, t);
        let e = self.internal_energy_from_p_rho(P0_RP1181, rho);
        self.enthalpy_from_rho_e(rho, e)
    }

    fn cp_state(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return 1.4 * R_AIR_RP1181 / 0.4;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        self.cp_from_rho_e(u.rho, e)
    }

    fn gamma_state(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return 1.4;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        self.gamma_isentropic(u.rho, e)
    }

    fn temperature_from_p_rho(&self, p: f64, rho: f64) -> f64 {
        self.temperature_from_p_rho_internal(p, rho)
    }

    fn isothermal_wall_ghost_density(
        &self,
        _rho_int: f64,
        p_int: f64,
        _t_int: f64,
        t_ghost: f64,
    ) -> f64 {
        self.density_from_p_t_eq(p_int, t_ghost)
    }
}

// ─── Exact equilibrium-air normal shock (Rankine-Hugoniot) ───────────────────

/// Exact post-shock state for a steady normal shock in [`EquilibriumAir`],
/// solving the Rankine-Hugoniot conservation laws:
///
/// ```text
/// ρ₂ u₂             = ρ₁ u₁
/// p₂ + ρ₂ u₂²       = p₁ + ρ₁ u₁²
/// e₂ + p₂/ρ₂ + ½u₂² = e₁ + p₁/ρ₁ + ½u₁²
/// p₂                = p(ρ₂, e₂)   (NASA RP-1181)
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NormalShockEq {
    /// Upstream Mach number `M₁ = u₁ / a₁`.
    pub m1: f64,
    /// Downstream Mach number `M₂ = u₂ / a₂`.
    pub m2: f64,
    /// Upstream density `ρ₁` [kg/m³].
    pub rho1: f64,
    /// Downstream density `ρ₂` [kg/m³].
    pub rho2: f64,
    /// Downstream static pressure `p₂` \[Pa\].
    pub p2: f64,
    /// Downstream static temperature `T₂` \[K\].
    pub t2: f64,
    /// Downstream specific internal energy `e₂` [J/kg].
    pub e2: f64,
    /// Downstream equilibrium sound speed `a₂` [m/s].
    pub a2: f64,
    /// Downstream velocity `u₂` [m/s].
    pub u2: f64,
    /// Downstream compressibility `Z₂ = p₂ / (ρ₂ R T₂)`.
    pub z2: f64,
    /// Density ratio `ρ₂ / ρ₁`.
    pub rho_ratio: f64,
    /// Pressure ratio `p₂ / p₁`.
    pub p_ratio: f64,
    /// Temperature ratio `T₂ / T₁`.
    pub t_ratio: f64,
}

/// Solve the exact Rankine-Hugoniot normal-shock jump for [`EquilibriumAir`]
/// given upstream static pressure `p1` \[Pa\], static temperature `t1` \[K\], and
/// normal velocity `u1` [m/s] (must be supersonic, `u1 > a1`).
///
/// # Panics
/// Panics if `p1 <= 0`, `t1 <= 0`, or `u1 <= a1`.
pub fn normal_shock_equilibrium_air(
    eos: &EquilibriumAir,
    p1: f64,
    t1: f64,
    u1: f64,
) -> NormalShockEq {
    assert!(p1 > 0.0 && t1 > 0.0, "upstream (p1, t1) must be positive");
    let rho1 = eos.density_from_p_t_eq(p1, t1);
    let e1 = eos.internal_energy_from_p_rho(p1, rho1);
    let a1 = eos.sound_speed_from_rho_e(rho1, e1);
    let m1 = u1 / a1;
    assert!(
        m1 > 1.0,
        "normal shock requires supersonic upstream M1 > 1, got {m1}"
    );

    let h1 = e1 + p1 / rho1;
    let h0 = h1 + 0.5 * u1 * u1;

    // Unknown: r = ρ₁ / ρ₂ = u₂ / u₁ ∈ (0, 1).
    // Given r:
    //   ρ₂ = ρ₁ / r
    //   p₂ = p₁ + ρ₁ u₁² (1 - r)
    //   e₂ = h₀ - p₂ / ρ₂ - ½ u₁² r²  (from energy conservation)
    // Residual: F(r) = p_eos(ρ₂, e₂) - p₂ = 0.
    // As r -> 0+, ρ₂ -> ∞ and e₂ -> h₀ > 0, so p_eos(ρ₂, e₂) -> ∞ >> p₂ (F > 0).
    // At r = 1-, p_eos(ρ₂, e₂) < p₂ for M₁ > 1 (F < 0).
    let eval_r = |r: f64| -> (f64, f64, f64, f64) {
        let rho2 = rho1 / r;
        let p2 = p1 + rho1 * u1 * u1 * (1.0 - r);
        let e2 = h0 - p2 / rho2 - 0.5 * u1 * u1 * r * r;
        let p_eos = eos.pressure_from_rho_e(rho2, e2);
        (p_eos - p2, rho2, p2, e2)
    };

    let mut lo = 1e-4_f64;
    let mut hi = 1.0 - 1e-9_f64;
    while eval_r(lo).0 <= 0.0 && lo > 1e-9 {
        lo *= 0.5;
    }
    while eval_r(hi).0 >= 0.0 && hi > 0.5 {
        hi = 1.0 - 10.0 * (1.0 - hi);
    }
    assert!(
        eval_r(lo).0 > 0.0 && eval_r(hi).0 < 0.0,
        "failed to bracket equilibrium-air normal shock root for M1={m1}: F(lo)={}, F(hi)={}",
        eval_r(lo).0,
        eval_r(hi).0
    );

    for _ in 0..90 {
        let mid = 0.5 * (lo + hi);
        let (f, _, p2, _) = eval_r(mid);
        if f.abs() <= 1e-13 * p2 || (hi - lo) <= 1e-14 * mid {
            lo = mid;
            hi = mid;
            break;
        }
        if f > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    let r = 0.5 * (lo + hi);
    let (_, rho2, p2, e2) = eval_r(r);
    let u2 = u1 * r;
    let t2 = eos.temperature_from_rho_e(rho2, e2);
    let a2 = eos.sound_speed_from_rho_e(rho2, e2);
    let m2 = u2 / a2;
    let z2 = p2 / (rho2 * R_AIR_RP1181 * t2);

    NormalShockEq {
        m1,
        m2,
        rho1,
        rho2,
        p2,
        t2,
        e2,
        a2,
        u2,
        z2,
        rho_ratio: rho2 / rho1,
        p_ratio: p2 / p1,
        t_ratio: t2 / t1,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Verify Tables A1–A3 and A4–A6 against NASA RP-1181 Tables 10, 11, 12
    /// (juncture points A–E across densities 10⁻⁷ to 10³ amagats, pp. 23–24).
    #[test]
    fn matches_nasa_rp1181_juncture_tables_10_11_12() {
        let eq = EquilibriumAir::air();

        // Table 10 (p. 23): p(e, rho) at Point A (Z = 0.65), Point B, Point C, Point D.
        // Selected (log10(rho/rho0), Z_patch_boundary, expected_p_lower, expected_p_upper).
        let table10_cases: &[(f64, f64, f64, f64)] = &[
            // Region I (-7 <= Y <= -4.5): breaks at Z = 0.65, 1.50, 2.20, 3.05, 3.40
            (-7.0, 0.65, 1.79e-2, 1.81e-2),
            (-7.0, 1.50, 7.32e-2, 7.38e-2),
            (-7.0, 2.20, 1.90e-1, 1.90e-1),
            (-7.0, 3.05, 8.72e-1, 8.72e-1),
            (-7.0, 3.40, 2.62e0, 2.63e0),
            (-5.0, 1.50, 8.17e0, 8.19e0),
            (-5.0, 2.20, 2.16e1, 2.18e1),
            (-5.0, 3.05, 1.05e2, 1.06e2),
            (-5.0, 3.40, 3.15e2, 3.16e2),
            // Region II (-4.5 < Y <= -0.5): breaks at Z = 0.65, 1.50, 2.22, 2.95
            (-3.0, 0.65, 1.80e2, 1.81e2),
            (-3.0, 1.50, 9.12e2, 9.13e2),
            (-3.0, 2.22, 2.61e3, 2.63e3),
            (-3.0, 2.95, 1.09e4, 1.09e4),
            (-1.0, 1.50, 9.80e4, 9.81e4),
            (-1.0, 2.22, 3.08e5, 3.08e5),
            (-1.0, 2.95, 1.39e6, 1.39e6),
            // Region III (-0.5 < Y <= 3.0): breaks at Z = 0.65, 1.70, 2.35
            (0.0, 0.65, 1.80e5, 1.81e5),
            (0.0, 1.70, 1.36e6, 1.36e6),
            (0.0, 2.35, 4.11e6, 4.11e6),
            (2.0, 1.70, 1.45e8, 1.43e8),
            (2.0, 2.35, 4.91e8, 5.00e8),
        ];

        for &(y, z, p_lo_ref, p_hi_ref) in table10_cases {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            let e_lo = E0_RP1181 * 10.0_f64.powf(z - 1e-6);
            let e_hi = E0_RP1181 * 10.0_f64.powf(z + 1e-6);
            let p_lo = eq.pressure_from_rho_e(rho, e_lo);
            let p_hi = eq.pressure_from_rho_e(rho, e_hi);
            let err_lo = (p_lo - p_lo_ref).abs() / p_lo_ref;
            let err_hi = (p_hi - p_hi_ref).abs() / p_hi_ref;
            assert!(
                err_lo < 0.015,
                "Table 10 lower mismatch at Y={y}, Z={z}: got {p_lo:.4e}, ref {p_lo_ref:.4e} (rel {err_lo:.4})"
            );
            assert!(
                err_hi < 0.015,
                "Table 10 upper mismatch at Y={y}, Z={z}: got {p_hi:.4e}, ref {p_hi_ref:.4e} (rel {err_hi:.4})"
            );
        }

        // Table 11 (p. 23): a(e, rho) [m/s] at selected juncture points.
        let table11_cases: &[(f64, f64, f64, f64)] = &[
            (-7.0, 0.65, 440.0, 441.0),
            (-7.0, 1.50, 769.0, 790.0),
            (-7.0, 2.20, 1250.0, 1260.0),
            (-7.0, 3.05, 2718.0, 2733.0),
            (-7.0, 3.40, 4731.0, 4715.0),
            (-3.0, 1.50, 902.0, 904.0),
            (-3.0, 2.22, 1498.0, 1506.0),
            (-3.0, 2.95, 3115.0, 3116.0),
            (0.0, 0.65, 442.0, 441.0),
            (0.0, 1.70, 1120.0, 1118.0),
            (0.0, 2.35, 1924.0, 1924.0),
            (2.0, 1.70, 1171.0, 1164.0),
            (2.0, 2.35, 2141.0, 2166.0),
        ];

        for &(y, z, a_lo_ref, a_hi_ref) in table11_cases {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            let e_lo = E0_RP1181 * 10.0_f64.powf(z - 1e-6);
            let e_hi = E0_RP1181 * 10.0_f64.powf(z + 1e-6);
            let a_lo = eq.sound_speed_from_rho_e(rho, e_lo);
            let a_hi = eq.sound_speed_from_rho_e(rho, e_hi);
            let err_lo = (a_lo - a_lo_ref).abs() / a_lo_ref;
            let err_hi = (a_hi - a_hi_ref).abs() / a_hi_ref;
            assert!(
                err_lo < 0.015,
                "Table 11 lower mismatch at Y={y}, Z={z}: got {a_lo:.2}, ref {a_lo_ref:.2} (rel {err_lo:.4})"
            );
            assert!(
                err_hi < 0.015,
                "Table 11 upper mismatch at Y={y}, Z={z}: got {a_hi:.2}, ref {a_hi_ref:.2} (rel {err_hi:.4})"
            );
        }

        // Table 12 (p. 24): T(e, rho) [K] at Z_T breaks (0.25, 0.95, 1.40/1.45, 1.95/2.00).
        let table12_cases: &[(f64, f64, f64, f64)] = &[
            (-7.0, 0.25, 486.0, 481.0),
            (-7.0, 0.95, 2112.0, 2091.0),
            (-7.0, 1.40, 4033.0, 4034.0),
            (-7.0, 1.95, 7868.0, 7869.0),
            (-3.0, 0.25, 486.0, 481.0),
            (-3.0, 0.95, 2347.0, 2366.0),
            (-3.0, 1.40, 5090.0, 5088.0),
            (-3.0, 2.00, 11190.0, 11177.0),
            (0.0, 0.25, 486.0, 482.0),
            (0.0, 0.95, 2408.0, 2414.0),
            (0.0, 1.45, 6242.0, 6265.0),
            (2.0, 0.95, 2416.0, 2416.0),
            (2.0, 1.45, 6955.0, 6960.0),
        ];

        for &(y, z_t, t_lo_ref, t_hi_ref) in table12_cases {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            let p_lo = P0_RP1181 * 10.0_f64.powf(y + z_t - 1e-6);
            let p_hi = P0_RP1181 * 10.0_f64.powf(y + z_t + 1e-6);
            let t_lo = eq.temperature_from_p_rho_internal(p_lo, rho);
            let t_hi = eq.temperature_from_p_rho_internal(p_hi, rho);
            let err_lo = (t_lo - t_lo_ref).abs() / t_lo_ref;
            let err_hi = (t_hi - t_hi_ref).abs() / t_hi_ref;
            assert!(
                err_lo < 0.015,
                "Table 12 lower mismatch at Y={y}, Z_T={z_t}: got {t_lo:.2}, ref {t_lo_ref:.2} (rel {err_lo:.4})"
            );
            assert!(
                err_hi < 0.015,
                "Table 12 upper mismatch at Y={y}, Z_T={z_t}: got {t_hi:.2}, ref {t_hi_ref:.2} (rel {err_hi:.4})"
            );
        }
    }

    /// The fits have small steps between their `Z` pieces. Differences across such a step would give a
    /// specific heat up to ten times too small or far too large; at the step it must be that beside it.
    /// Beside it, it must be the change of enthalpy with temperature at constant pressure.
    #[test]
    fn specific_heat_has_no_spikes_where_the_fits_join() {
        let eq = EquilibriumAir::air();
        let at_pressure = |p: f64, rho: f64| (rho, eq.internal_energy_from_p_rho(p, rho));
        let near = |a: f64, b: f64, tolerance: f64, case: &str| {
            assert!((a / b - 1.0).abs() < tolerance, "{case}: {a:.1} against {b:.1} J/(kg K)");
        };
        let regions = [
            (-4.8, [1.50, 2.20, 3.05], [0.95, 1.40, 1.95]),
            (-2.4, [1.50, 2.22, 2.95], [0.95, 1.40, 2.00]),
            (0.5, [1.70, 2.35, 1.70], [0.95, 1.45, 0.95]),
        ];
        for (y, of_energy, of_temperature) in regions {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            let energies = of_energy.iter().map(|z| E0_RP1181 * 10.0_f64.powf(*z));
            let pressures = of_temperature.iter().map(|z| P0_RP1181 * 10.0_f64.powf(y + z));
            let joints: Vec<f64> = energies.chain(pressures.map(|p| at_pressure(p, rho).1)).collect();
            for e in joints {
                for side in [-1.0, 1.0] {
                    let case = format!("Y {y}, e {e:.4e} J/kg, side {side}");
                    let cp = eq.cp_from_rho_e(rho, e * (1.0 + side * 1e-6));
                    near(cp, eq.cp_from_rho_e(rho, e * (1.0 + side * 3e-4)), 0.02, &case);
                    // Two states at the same pressure, a few kelvin apart. Nearer to a step of the pressure
                    // two energies can belong to one pressure.
                    let e = e * (1.0 + side * 0.03);
                    let p = eq.pressure_from_rho_e(rho, e);
                    let [(h1, t1), (h2, t2)] = [-1e-3, 1e-3].map(|d| {
                        let (rho, e) = at_pressure(p, rho * (1.0 + d));
                        (eq.enthalpy_from_rho_e(rho, e), eq.temperature_from_rho_e(rho, e))
                    });
                    near(eq.cp_from_rho_e(rho, e), (h2 - h1) / (t2 - t1), 1e-3, &case);
                }
            }
        }
    }

    #[test]
    fn cons_prim_roundtrip_across_regimes() {
        let eq = EquilibriumAir::air();
        for &y in &[-6.0, -4.5, -2.5, -0.5, 0.0, 1.5] {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            for &z in &[0.3, 1.0, 1.8, 2.5, 2.8] {
                if y > -0.6 && z > 2.7 {
                    continue; // above 25 000 K ceiling in Region III
                }
                let e = E0_RP1181 * 10.0_f64.powf(z);
                let p = eq.pressure_from_rho_e(rho, e);
                let t = eq.temperature_from_rho_e(rho, e);
                let prim = PrimVar::new(rho, 1200.0, -300.0, 50.0, p, t);
                let cons = eq.prim_to_cons(&prim);
                let prim2 = eq.cons_to_prim(&cons);
                assert!((prim2.rho - prim.rho).abs() / prim.rho < 1e-12);
                assert!((prim2.p - prim.p).abs() / prim.p < 1e-11, "Y={y}, Z={z}: p={} vs {}", prim2.p, prim.p);
                assert!((prim2.t - prim.t).abs() / prim.t < 1e-10, "Y={y}, Z={z}: t={} vs {}", prim2.t, prim.t);
                let a = eq.sound_speed(&cons);
                assert!(a.is_finite() && a > 0.0, "non-positive sound speed at Y={y}, Z={z}: {a}");
            }
        }
    }

    #[test]
    fn density_boundary_interpolation_is_continuous() {
        let eq = EquilibriumAir::air();
        for &y_b in &[-4.5_f64, -0.5_f64] {
            for &z in &[0.5, 1.2, 2.0, 2.7] {
                let e = E0_RP1181 * 10.0_f64.powf(z);
                let rho_l = RHO0_RP1181 * 10.0_f64.powf(y_b - 1e-6);
                let rho_r = RHO0_RP1181 * 10.0_f64.powf(y_b + 1e-6);
                let gt_l = eq.gamma_tilde(rho_l, e);
                let gt_r = eq.gamma_tilde(rho_r, e);
                let a_l = eq.sound_speed_from_rho_e(rho_l, e);
                let a_r = eq.sound_speed_from_rho_e(rho_r, e);
                let t_l = eq.temperature_from_rho_e(rho_l, e);
                let t_r = eq.temperature_from_rho_e(rho_r, e);
                assert!((gt_l - gt_r).abs() < 1e-3, "gamma_tilde jump at Y={y_b}, Z={z}: {gt_l} vs {gt_r}");
                assert!((a_l - a_r).abs() / a_l < 1e-3, "a jump at Y={y_b}, Z={z}: {a_l} vs {a_r}");
                assert!((t_l - t_r).abs() / t_l < 1e-3, "T jump at Y={y_b}, Z={z}: {t_l} vs {t_r}");
            }
        }
    }

    #[test]
    fn normal_shock_mach_4_to_15_dissociation_physics() {
        let eq = EquilibriumAir::air();
        let tp = crate::ThermallyPerfectGas::air();
        let cp = crate::IdealGas::air();
        let p1 = 1000.0; // 1 kPa (high-altitude hypersonic flight)
        let t1 = 300.0;
        let rho1 = eq.density_from_p_t_eq(p1, t1);
        let e1 = eq.internal_energy_from_p_rho(p1, rho1);
        let a1 = eq.sound_speed_from_rho_e(rho1, e1);

        for &m1 in &[4.0, 6.0, 8.0, 10.0, 12.0, 15.0] {
            let u1 = m1 * a1;
            let sh_eq = normal_shock_equilibrium_air(&eq, p1, t1, u1);
            let sh_tp = crate::normal_shock_thermally_perfect(&tp, p1, t1, u1);
            let sh_cp_t2 = t1 * crate::gasdynamics::normal_shock_t_ratio(m1, cp.gamma);
            let sh_cp_rho_ratio = crate::gasdynamics::normal_shock_rho_ratio(m1, cp.gamma);

            // Conservation laws to machine precision
            let mass_err = (sh_eq.rho2 * sh_eq.u2 - sh_eq.rho1 * u1).abs() / (sh_eq.rho1 * u1);
            let mom_err = ((sh_eq.p2 + sh_eq.rho2 * sh_eq.u2 * sh_eq.u2)
                - (p1 + sh_eq.rho1 * u1 * u1))
                .abs()
                / (p1 + sh_eq.rho1 * u1 * u1);
            let h1 = e1 + p1 / rho1;
            let h2 = sh_eq.e2 + sh_eq.p2 / sh_eq.rho2;
            let eng_err = ((h2 + 0.5 * sh_eq.u2 * sh_eq.u2) - (h1 + 0.5 * u1 * u1)).abs()
                / (h1 + 0.5 * u1 * u1);
            assert!(mass_err < 1e-12 && mom_err < 1e-12 && eng_err < 1e-12);

            // At M >= 10, O2/N2 dissociation causes huge T2 drop and rho2/rho1 rise vs TP and CP!
            if m1 >= 10.0 {
                assert!(
                    sh_eq.t2 < sh_tp.t2 && sh_tp.t2 < sh_cp_t2,
                    "M={m1}: expected T2_eq ({}) < T2_tp ({}) < T2_cp ({})",
                    sh_eq.t2,
                    sh_tp.t2,
                    sh_cp_t2
                );
                assert!(
                    sh_eq.rho_ratio > sh_tp.rho_ratio && sh_tp.rho_ratio > sh_cp_rho_ratio,
                    "M={m1}: expected rho_ratio_eq ({}) > tp ({}) > cp ({})",
                    sh_eq.rho_ratio,
                    sh_tp.rho_ratio,
                    sh_cp_rho_ratio
                );
                assert!(sh_eq.z2 > 1.05, "M={m1}: expected dissociation Z2 > 1.05, got {}", sh_eq.z2);
            }
        }
    }

    #[test]
    fn low_pressure_wake_grid_p_1e_3_to_10_pa_t_50_to_20000_k() {
        let eq = EquilibriumAir::air();

        // Log-spaced grid across p in [1e-3, 10] Pa and T in [50, 20000] K.
        let n_p = 17usize;
        let n_t = 27usize;
        for ip in 0..n_p {
            let log_p = -3.0 + 4.0 * (ip as f64) / ((n_p - 1) as f64);
            let p = 10.0_f64.powf(log_p);
            for it in 0..n_t {
                let log_t = 50.0_f64.log10()
                    + (20_000.0_f64.log10() - 50.0_f64.log10()) * (it as f64) / ((n_t - 1) as f64);
                let t = 10.0_f64.powf(log_t);

                let rho = eq.density_from_p_t_eq(p, t);
                assert!(
                    rho.is_finite() && rho > 0.0,
                    "invalid rho at p={p:.3e}, T={t:.1}: {rho}"
                );

                let e = eq.internal_energy_from_p_rho(p, rho);
                assert!(
                    e.is_finite() && e > 0.0,
                    "invalid e at p={p:.3e}, T={t:.1}: {e}"
                );

                let p_rt = eq.pressure_from_rho_e(rho, e);
                let t_rt = eq.temperature_from_rho_e(rho, e);
                let a = eq.sound_speed_from_rho_e(rho, e);
                let cp = eq.cp_from_rho_e(rho, e);
                let gs = eq.gamma_isentropic(rho, e);
                let zc = eq.compressibility(rho, e);

                assert!(
                    p_rt.is_finite() && (p_rt - p).abs() / p < 1e-11,
                    "p round-trip at p={p:.3e}, T={t:.1}: got {p_rt:.6e}"
                );
                assert!(
                    t_rt.is_finite() && (t_rt - t).abs() / t < 1e-10,
                    "T round-trip at p={p:.3e}, T={t:.1}: got {t_rt:.4}"
                );
                assert!(
                    a.is_finite() && a > 50.0,
                    "invalid sound speed at p={p:.3e}, T={t:.1}: {a}"
                );
                assert!(
                    cp.is_finite() && (500.0..=5.0e4).contains(&cp),
                    "invalid cp at p={p:.3e}, T={t:.1}: {cp}"
                );
                assert!(
                    gs.is_finite() && gs > 1.0 && gs < 2.0,
                    "invalid gamma_s at p={p:.3e}, T={t:.1}: {gs}"
                );
                assert!(
                    zc.is_finite() && (0.99..10.0).contains(&zc),
                    "invalid compressibility at p={p:.3e}, T={t:.1}: {zc}"
                );

                // Cold ideal-gas regime (T <= 480 K): exact Z_comp == 1.0.
                if t <= 480.0 {
                    assert!(
                        (zc - 1.0).abs() < 1e-12,
                        "expected ideal gas Z_comp=1 at p={p:.3e}, T={t:.1}: {zc}"
                    );
                }

                // Cons <-> Prim round-trip at hypersonic wake velocity.
                let prim = PrimVar::new(rho, 3500.0, -400.0, 120.0, p, t);
                let cons = eq.prim_to_cons(&prim);
                let prim2 = eq.cons_to_prim(&cons);
                assert!((prim2.rho - rho).abs() / rho < 1e-12);
                assert!(
                    (prim2.p - p).abs() / p < 1e-9,
                    "cons_to_prim p mismatch at p={p:.3e}, T={t:.1}: {} vs {p}",
                    prim2.p
                );
                assert!(
                    (prim2.t - t).abs() / t < 1e-8,
                    "cons_to_prim T mismatch at p={p:.3e}, T={t:.1}: {} vs {t}",
                    prim2.t
                );
                let a_cons = eq.sound_speed(&cons);
                assert!(a_cons.is_finite() && a_cons > 0.0);
            }
        }
    }

    #[test]
    fn property_low_pressure_random_samples_and_monotonicity() {
        let eq = EquilibriumAir::air();

        // Deterministic splitmix64 PRNG (zero external dependencies, reproducible).
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_u01 = || -> f64 {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            ((z >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
        };

        // 512 random samples across p in [1e-3, 10] Pa, T in [50, 20000] K.
        // NASA RP-1181 Table A1 has small (~1%) C0 juncture steps at Z = 0.65,
        // 1.50, 2.20, 3.05, 3.40 (Table 10); away from those seams p round-trips
        // to < 1e-11, and on a seam it is bounded by the published step (< 1.5%).
        const A1_SEAMS: [f64; 5] = [0.65, 1.50, 2.20, 3.05, 3.40];
        for _ in 0..512 {
            let p = 10.0_f64.powf(-3.0 + 4.0 * next_u01());
            let t = 10.0_f64.powf(
                50.0_f64.log10() + (20_000.0_f64.log10() - 50.0_f64.log10()) * next_u01(),
            );
            let rho = eq.density_from_p_t_eq(p, t);
            let e = eq.internal_energy_from_p_rho(p, rho);
            let p2 = eq.pressure_from_rho_e(rho, e);
            let t2 = eq.temperature_from_rho_e(rho, e);
            let a = eq.sound_speed_from_rho_e(rho, e);
            assert!(rho.is_finite() && rho > 0.0);
            assert!(e.is_finite() && e > 0.0);
            let z = (e / E0_RP1181).log10();
            let on_seam = A1_SEAMS.iter().any(|&zs| (z - zs).abs() < 1e-3);
            let p_tol = if on_seam { 0.015 } else { 1e-11 };
            let t_tol = if on_seam { 0.02 } else { 1e-10 };
            assert!(
                p2.is_finite() && (p2 - p).abs() / p < p_tol,
                "p round-trip failed at p={p:.3e}, T={t:.1}, Z={z:.5}: p2={p2:.6e} (rel={:.3e})",
                (p2 - p).abs() / p
            );
            assert!(
                t2.is_finite() && (t2 - t).abs() / t < t_tol,
                "T round-trip failed at p={p:.3e}, T={t:.1}, Z={z:.5}: t2={t2:.4} (rel={:.3e})",
                (t2 - t).abs() / t
            );
            assert!(a.is_finite() && a > 0.0);
        }

        // Strict monotonicity of p(rho, e) in e and T(p, rho) in rho below Y = -7.
        for &y in &[-12.0_f64, -9.0, -7.5, -7.0, -4.5, -2.0, 0.0, 2.5] {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            let mut prev_p = 0.0_f64;
            for iz in -30..=70 {
                let z = (iz as f64) * 0.1;
                let e = E0_RP1181 * 10.0_f64.powf(z);
                let p = eq.pressure_from_rho_e(rho, e);
                let a = eq.sound_speed_from_rho_e(rho, e);
                let t = eq.temperature_from_rho_e(rho, e);
                assert!(
                    p.is_finite() && p > prev_p,
                    "p not strictly increasing at Y={y}, Z={z}: p={p} <= prev={prev_p}"
                );
                assert!(
                    a.is_finite() && a > 0.0,
                    "non-positive or NaN sound speed at Y={y}, Z={z}: a={a}"
                );
                assert!(
                    t.is_finite() && t > 0.0,
                    "non-positive or NaN temperature at Y={y}, Z={z}: T={t}"
                );
                prev_p = p;
            }
        }
    }

    #[test]
    fn ultra_low_density_sound_speed_thermodynamic_consistency_and_continuity() {
        let eq = EquilibriumAir::air();

        // Below Y = -7.0, gamma_tilde is independent of rho, so a_eos must
        // match the exact thermodynamic identity a^2 = (dp/drho)_e + (p/rho^2)(dp/de)_rho.
        for &y in &[-12.0_f64, -9.5, -8.0] {
            let rho = RHO0_RP1181 * 10.0_f64.powf(y);
            for &z in &[0.2, 1.0, 1.8, 2.6, 3.2, 3.6, 4.5] {
                let e = E0_RP1181 * 10.0_f64.powf(z);
                let p = eq.pressure_from_rho_e(rho, e);
                let eps = 1e-6;
                let dp_de = (eq.pressure_from_rho_e(rho, e * (1.0 + eps))
                    - eq.pressure_from_rho_e(rho, e * (1.0 - eps)))
                    / (2.0 * eps * e);
                let dp_drho = (eq.pressure_from_rho_e(rho * (1.0 + eps), e)
                    - eq.pressure_from_rho_e(rho * (1.0 - eps), e))
                    / (2.0 * eps * rho);
                let a_fd = (dp_drho + (p / (rho * rho)) * dp_de).sqrt();
                let a_eos = eq.sound_speed_from_rho_e(rho, e);
                let rel = (a_eos - a_fd).abs() / a_fd;
                assert!(
                    rel < 1e-7,
                    "a_eos thermodynamic mismatch at Y={y}, Z={z}: a_eos={a_eos}, a_fd={a_fd}, rel={rel:.3e}"
                );
            }
        }

        // Continuity across the Y = -7.0 (rho/rho0 = 1e-7) floor.
        for &z in &[0.3, 1.1, 2.0, 2.8, 3.5] {
            let e = E0_RP1181 * 10.0_f64.powf(z);
            let rho_lo = RHO0_RP1181 * 10.0_f64.powf(-7.0 - 1e-6);
            let rho_hi = RHO0_RP1181 * 10.0_f64.powf(-7.0 + 1e-6);
            let gt_lo = eq.gamma_tilde(rho_lo, e);
            let gt_hi = eq.gamma_tilde(rho_hi, e);
            let t_lo = eq.temperature_from_rho_e(rho_lo, e);
            let t_hi = eq.temperature_from_rho_e(rho_hi, e);
            assert!(
                (gt_lo - gt_hi).abs() < 1e-6,
                "gamma_tilde discontinuity at Y=-7, Z={z}: {gt_lo} vs {gt_hi}"
            );
            assert!(
                (t_lo - t_hi).abs() / t_hi < 1e-5,
                "T discontinuity at Y=-7, Z={z}: {t_lo} vs {t_hi}"
            );
        }
    }

    #[test]
    fn positivity_tripwire_semantics_preserved() {
        let eq = EquilibriumAir::air();

        // rho <= 0 or non-finite -> NaN everywhere.
        for &bad_rho in &[0.0, -1e-10, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(eq.gamma_tilde(bad_rho, 1e5).is_nan());
            assert!(eq.pressure_from_rho_e(bad_rho, 1e5).is_nan());
            assert!(eq.sound_speed_from_rho_e(bad_rho, 1e5).is_nan());
            assert!(eq.temperature_from_rho_e(bad_rho, 1e5).is_nan());
            let u = ConsVar::new(bad_rho, 0.0, 0.0, 0.0, 1e5);
            assert!(eq.pressure(&u).is_nan());
            assert!(eq.sound_speed(&u).is_nan());
            assert!(eq.cons_to_prim(&u).p.is_nan());
        }

        // rho > 0 (both nominal and below Y = -7 floor) and e <= 0 -> p <= 0, a = NaN.
        for &rho in &[1e-10, 1e-8, 1.0] {
            for &bad_e in &[0.0, -1.0, -1e5] {
                let p = eq.pressure_from_rho_e(rho, bad_e);
                let t = eq.temperature_from_rho_e(rho, bad_e);
                let a = eq.sound_speed_from_rho_e(rho, bad_e);
                assert!(p.is_finite() && p <= 0.0, "expected p <= 0 for rho={rho}, e={bad_e}, got {p}");
                if bad_e < 0.0 {
                    assert!(p < 0.0, "expected p < 0 for rho={rho}, e={bad_e}, got {p}");
                } else {
                    assert_eq!(p, 0.0);
                }
                assert!(t.is_finite() && t <= 0.0);
                assert!(a.is_nan());

                let u = ConsVar::new(rho, 0.0, 0.0, 0.0, rho * bad_e);
                let p_u = eq.pressure(&u);
                assert!(p_u.is_finite() && p_u <= 0.0);
                assert!(eq.sound_speed(&u).is_nan());
                assert!(eq.cons_to_prim(&u).p <= 0.0);
            }
        }
    }

    #[test]
    fn low_pressure_normal_shock_and_wake_expansion() {
        let eq = EquilibriumAir::air();
        // Ultra-low-pressure hypersonic freestream (p_inf = 1 Pa, T_inf = 200 K),
        // post-shock stagnation/static pressures <= 334 Pa for M1 <= 16.
        let p1 = 1.0;
        let t1 = 200.0;
        let rho1 = eq.density_from_p_t_eq(p1, t1);
        let e1 = eq.internal_energy_from_p_rho(p1, rho1);
        let a1 = eq.sound_speed_from_rho_e(rho1, e1);

        for &m1 in &[5.0, 10.0, 15.0, 16.0] {
            let u1 = m1 * a1;
            let sh = normal_shock_equilibrium_air(&eq, p1, t1, u1);
            assert!(sh.p2.is_finite() && sh.p2 > p1 && sh.p2 <= 334.0);
            assert!(sh.t2.is_finite() && sh.t2 > t1);
            assert!(sh.a2.is_finite() && sh.a2 > 0.0);
            let mass_err = (sh.rho2 * sh.u2 - sh.rho1 * u1).abs() / (sh.rho1 * u1);
            assert!(mass_err < 1e-12);
        }
    }
}
