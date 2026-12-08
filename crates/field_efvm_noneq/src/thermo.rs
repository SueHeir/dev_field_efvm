//! Five-species air (`N2`, `O2`, `NO`, `N`, `O`) two-temperature thermodynamics
//! built on NASA Glenn 9-coefficient polynomials (`NASA/TP-2002-211556`).
//!
//! # Primary sources
//!
//! 1. **NASA Glenn 9-coefficient species polynomials (200–20,000 K):**
//!    B. J. McBride, M. J. Zehe, and S. Gordon, *NASA Glenn Coefficients for
//!    Calculating Thermodynamic Properties of Individual Species*,
//!    **NASA/TP-2002-211556** (September 2002), NTRS `20020085330`.
//!    Standard reference pressure `p° = 1 bar = 100,000 Pa`; universal gas
//!    constant `R_u = 8.314510 J/(mol·K)`.
//! 2. **Two-temperature energy decomposition & characteristic vibrational
//!    temperatures:**
//!    P. A. Gnoffo, R. N. Gupta, and J. L. Shinn, *Conservation Equations and
//!    Physical Models for Hypersonic Air Flows in Thermal and Chemical
//!    Nonequilibrium*, **NASA TP-2867** (February 1989);
//!    C. Park, *Review of Chemical-Kinetic Problems of Future NASA Missions,
//!    I: Earth Entries*, **J. Thermophys. Heat Transfer** 7(3):385–398 (1993).
//!
//! # Two-temperature energy decomposition (Park 1993; Gnoffo, Gupta & Shinn 1989)
//!
//! For each diatomic species `s ∈ {N2, O2, NO}`, the vibrational energy per
//! unit mass is the quantum harmonic oscillator:
//!
//! ```text
//! e_v,s(T_v) = R_s * theta_v,s / (exp(theta_v,s / T_v) - 1)
//! ```
//!
//! and `e_v,s = 0` for atomic species `{N, O}`. Electronic excitation energy
//! for all 5 species (`N2, O2, NO, N, O`) is tracked in Boltzmann equilibrium
//! at the vibro-electronic temperature `T_v` using spectroscopic energy levels
//! `(g_i, theta_el,i)` from Huber & Herzberg (1979) / Moore (1975, 1976) /
//! Park (1990):
//!
//! ```text
//! e_el,s(T_v) = R_s * [sum_i g_{i,s} theta_{el,i,s} exp(-theta_{el,i,s} / T_v)]
//!                   / [sum_i g_{i,s} exp(-theta_{el,i,s} / T_v)]
//! ```
//!
//! The combined vibro-electronic energy per unit mass is:
//!
//! ```text
//! e_ve,s(T_v) = e_v,s(T_v) + e_el,s(T_v)
//! ```
//!
//! The translational-rotational plus formation internal energy follows
//! standard Park (1993) / Gnoffo, Gupta & Shinn (1989, NASA TP-2867)
//! two-temperature thermodynamics:
//!
//! ```text
//! e_tr,s(T) = c_v,tr,s * T + e_0,s
//! ```
//!
//! with `c_v,tr,s = (5/2) R_s` for diatomic molecules (`N2, O2, NO`) and
//! `c_v,tr,s = (3/2) R_s` for atoms (`N, O`), and zero-point formation energy
//! `e_0,s` anchored identically to `NASA/TP-2002-211556` at `T_ref = 298.15 K`:
//! `e_0,s = e_s^{NASA9}(298.15) - c_v,tr,s * 298.15 - e_ve,s(298.15)`.
//! Separating high-temperature electronic excitation from `e_tr,s(T)` into
//! `e_ve,s(T_v)` ensures:
//! - Frozen diatomic air preserves `gamma_f = 1.4` identically at all
//!   temperatures (200–30,000 K), and frozen atomic mixtures preserve
//!   `gamma_f = 5/3` identically,
//! - `e_tr,s(T)` is smooth and exact across the NASA9 `6000 K` knot, allowing
//!   exact closed-form `invert_t` to machine precision (`~1e-15`),
//! - `e_ve,s(T_v)` is `C^∞` smooth, non-negative, and strictly increasing
//!   (`c_v,ve,s(T_v) > 0`) for all `T_v > 0`, capturing high-temperature
//!   electronic energy storage for both molecules and atoms,
//! - Standard-state heats of formation at `298.15 K` and Gibbs free energies
//!   `G°_s(T) = H°_s(T) - T S°_s(T)` match `NASA/TP-2002-211556` directly.

use field_efvm_eos::{Nasa9Interval, R_UNIVERSAL_NASA};

/// Number of species in the 5-species neutral air model (`N2, O2, NO, N, O`).
pub const NUM_SPECIES: usize = 5;

/// Number of molecular (diatomic, vibrationally active) species (`N2, O2, NO`).
/// Diatomic species occupy indices `0..NUM_DIATOMICS`; atoms occupy `3..5`.
pub const NUM_DIATOMICS: usize = 3;

/// Universal gas constant from NASA/TP-2002-211556, Appendix A [J/(mol·K)].
pub const R_UNIVERSAL: f64 = R_UNIVERSAL_NASA;

/// Avogadro's constant [1/mol] (CODATA / NASA/TP-2002-211556).
pub const AVOGADRO: f64 = 6.022_140_76e23;

/// Boltzmann constant [J/K] (`R_u / N_A` consistent to 6 digits).
pub const K_BOLTZMANN: f64 = R_UNIVERSAL / AVOGADRO;

/// Standard reference pressure for NASA/TP-2002-211556 polynomials [Pa] (1 bar).
pub const P_REF_STD: f64 = 100_000.0;

/// Standard atmosphere [Pa] (used by Millikan & White 1963 `p * tau_v` in atm·s).
pub const P_ATM: f64 = 101_325.0;

/// Species index for 5-species neutral air.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(usize)]
pub enum Species {
    N2 = 0,
    O2 = 1,
    NO = 2,
    N = 3,
    O = 4,
}

impl Species {
    /// All 5 species in canonical index order.
    pub const ALL: [Species; NUM_SPECIES] = [
        Species::N2,
        Species::O2,
        Species::NO,
        Species::N,
        Species::O,
    ];

    /// Short chemical symbol.
    #[inline]
    pub const fn name(self) -> &'static str {
        SPECIES_NAMES[self as usize]
    }

    /// True for diatomic species (`N2`, `O2`, `NO`).
    #[inline]
    pub const fn is_diatomic(self) -> bool {
        (self as usize) < NUM_DIATOMICS
    }
}

/// Species names in canonical index order `[N2, O2, NO, N, O]`.
pub const SPECIES_NAMES: [&str; NUM_SPECIES] = ["N2", "O2", "NO", "N", "O"];

/// Atomic molar mass of nitrogen `N` [kg/mol] (IUPAC / NASA/TP-2002-211556).
pub const M_ATOM_N: f64 = 0.014_006_7;

/// Atomic molar mass of oxygen `O` [kg/mol] (IUPAC / NASA/TP-2002-211556).
pub const M_ATOM_O: f64 = 0.015_999_4;

/// Species molar masses `M_s` [kg/mol].
/// Constructed strictly from `M_ATOM_N` and `M_ATOM_O` so that stoichiometric
/// mass conservation `sum_s nu_{s,r} M_s == 0` holds to machine precision.
pub const MOLAR_MASS: [f64; NUM_SPECIES] = [
    2.0 * M_ATOM_N,         // N2: 0.0280134
    2.0 * M_ATOM_O,         // O2: 0.0319988
    M_ATOM_N + M_ATOM_O,    // NO: 0.0300061
    M_ATOM_N,               // N:  0.0140067
    M_ATOM_O,               // O:  0.0159994
];

/// Inverse molar masses `1 / M_s` [mol/kg].
pub const INV_MOLAR_MASS: [f64; NUM_SPECIES] = [
    1.0 / MOLAR_MASS[0],
    1.0 / MOLAR_MASS[1],
    1.0 / MOLAR_MASS[2],
    1.0 / MOLAR_MASS[3],
    1.0 / MOLAR_MASS[4],
];

/// Specific gas constants `R_s = R_u / M_s` [J/(kg·K)].
pub const SPECIES_R: [f64; NUM_SPECIES] = [
    R_UNIVERSAL / MOLAR_MASS[0],
    R_UNIVERSAL / MOLAR_MASS[1],
    R_UNIVERSAL / MOLAR_MASS[2],
    R_UNIVERSAL / MOLAR_MASS[3],
    R_UNIVERSAL / MOLAR_MASS[4],
];

/// Elemental nitrogen count per molecule `[N2, O2, NO, N, O]`.
pub const ELEM_N: [f64; NUM_SPECIES] = [2.0, 0.0, 1.0, 1.0, 0.0];

/// Elemental oxygen count per molecule `[N2, O2, NO, N, O]`.
pub const ELEM_O: [f64; NUM_SPECIES] = [0.0, 2.0, 1.0, 0.0, 1.0];

/// Characteristic vibrational temperatures `theta_v,s` [K] for the three
/// diatomic species `[N2, O2, NO]` (Gnoffo, Gupta & Shinn 1989, NASA TP-2867;
/// Park 1993).
pub const THETA_V: [f64; NUM_DIATOMICS] = [
    3395.0, // N2
    2273.0, // O2
    2740.0, // NO
];

/// Constant translational-rotational specific heats `c_v,tr,s` [J/(kg·K)]:
/// `(5/2) R_s` for diatomic molecules (`N2, O2, NO`) and `(3/2) R_s` for atoms
/// (`N, O`) per Park (1993) and Gnoffo, Gupta & Shinn (1989, NASA TP-2867).
pub const SPECIES_CV_TR: [f64; NUM_SPECIES] = [
    2.5 * SPECIES_R[0], // N2
    2.5 * SPECIES_R[1], // O2
    2.5 * SPECIES_R[2], // NO
    1.5 * SPECIES_R[3], // N
    1.5 * SPECIES_R[4], // O
];

/// Spectroscopic electronic energy level `(degeneracy g_i, theta_el,i [K])`.
/// Characteristic temperatures `theta_el = (h c / k_B) * T_e` using CODATA 2018
/// `h c / k_B = 1.4387768775039338 K·cm`.
#[derive(Debug, Clone, Copy)]
pub struct ElectronicLevel {
    pub g: f64,
    pub theta_k: f64,
}

/// CODATA 2018 second radiation constant `h c / k_B` in `K·cm`.
const HC_OVER_KB_CM: f64 = 1.438_776_877_503_933_8;

/// Electronic energy levels for `[N2, O2, NO, N, O]` from primary spectroscopic
/// compilations:
/// - Diatomics (`N2, O2, NO`): Huber & Herzberg (1979), *Constants of Diatomic
///   Molecules* (NIST WebBook) and Park (1990), Table 1.1.
/// - Atoms (`N, O`): Moore (1975, 1976) / NIST Atomic Spectra Database (same
///   primary tables used by McBride, Zehe & Gordon, NASA/TP-2002-211556).
pub const ELECTRONIC_LEVELS: [&[ElectronicLevel]; NUM_SPECIES] = [
    // 0: N2 (X 1Sigma_g+, A 3Sigma_u+, B 3Pi_g, W 3Delta_u, B' 3Sigma_u-, a' 1Sigma_u-, a 1Pi_g, w 1Delta_u, C 3Pi_u)
    &[
        ElectronicLevel { g: 1.0, theta_k: 0.0 },
        ElectronicLevel { g: 3.0, theta_k: 50_203.6 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 59_619.3 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 59_808.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 3.0, theta_k: 66_272.5 * HC_OVER_KB_CM },
        ElectronicLevel { g: 1.0, theta_k: 68_152.7 * HC_OVER_KB_CM },
        ElectronicLevel { g: 2.0, theta_k: 69_283.1 * HC_OVER_KB_CM },
        ElectronicLevel { g: 2.0, theta_k: 72_097.4 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 89_136.9 * HC_OVER_KB_CM },
    ],
    // 1: O2 (X 3Sigma_g-, a 1Delta_g, b 1Sigma_g+, c 1Sigma_u-, A' 3Delta_u, A 3Sigma_u+, B 3Sigma_u-)
    &[
        ElectronicLevel { g: 3.0, theta_k: 0.0 },
        ElectronicLevel { g: 2.0, theta_k: 7_918.1 * HC_OVER_KB_CM },
        ElectronicLevel { g: 1.0, theta_k: 13_195.1 * HC_OVER_KB_CM },
        ElectronicLevel { g: 1.0, theta_k: 33_057.3 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 34_692.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 3.0, theta_k: 35_397.8 * HC_OVER_KB_CM },
        ElectronicLevel { g: 3.0, theta_k: 49_793.3 * HC_OVER_KB_CM },
    ],
    // 2: NO (X 2Pi_1/2, X 2Pi_3/2, a 4Pi, A 2Sigma+, B 2Pi, b 4Sigma-, C 2Pi, D 2Sigma+, B' 2Delta)
    &[
        ElectronicLevel { g: 2.0, theta_k: 0.0 },
        ElectronicLevel { g: 2.0, theta_k: 121.1 * HC_OVER_KB_CM },
        ElectronicLevel { g: 8.0, theta_k: 38_440.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 2.0, theta_k: 43_965.7 * HC_OVER_KB_CM },
        ElectronicLevel { g: 4.0, theta_k: 45_913.6 * HC_OVER_KB_CM },
        ElectronicLevel { g: 4.0, theta_k: 48_000.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 4.0, theta_k: 52_126.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 2.0, theta_k: 53_084.7 * HC_OVER_KB_CM },
        ElectronicLevel { g: 4.0, theta_k: 60_364.2 * HC_OVER_KB_CM },
    ],
    // 3: N (2p3 4S^o, 2D^o, 2P^o; 3s 4P, 2P; 2s2p4 4P)
    &[
        ElectronicLevel { g: 4.0, theta_k: 0.0 },
        ElectronicLevel { g: 10.0, theta_k: 19_228.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 28_839.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 12.0, theta_k: 83_355.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 6.0, theta_k: 86_175.0 * HC_OVER_KB_CM },
        ElectronicLevel { g: 12.0, theta_k: 88_181.0 * HC_OVER_KB_CM },
    ],
    // 4: O (2p4 3P_2, 3P_1, 3P_0, 1D_2, 1S_0; 3s 5S^o, 3S^o)
    &[
        ElectronicLevel { g: 5.0, theta_k: 0.0 },
        ElectronicLevel { g: 3.0, theta_k: 158.265 * HC_OVER_KB_CM },
        ElectronicLevel { g: 1.0, theta_k: 226.977 * HC_OVER_KB_CM },
        ElectronicLevel { g: 5.0, theta_k: 15_867.862 * HC_OVER_KB_CM },
        ElectronicLevel { g: 1.0, theta_k: 33_792.583 * HC_OVER_KB_CM },
        ElectronicLevel { g: 5.0, theta_k: 73_768.200 * HC_OVER_KB_CM },
        ElectronicLevel { g: 3.0, theta_k: 76_794.978 * HC_OVER_KB_CM },
    ],
];

/// Zero-point formation internal energies `e_0,s` [J/kg] anchored identically
/// to `NASA/TP-2002-211556` at `T_ref = 298.15 K`:
/// `e_0,s = e_s^{NASA9}(298.15) - c_v,tr,s * 298.15 - e_ve,s(298.15)`.
pub const SPECIES_E0: [f64; NUM_SPECIES] = [
    -3.097_345_998_855_490e5, // N2 (h_f0(298.15) = 0.000 kJ/mol)
    -2.714_364_357_847_275e5, // O2 (h_f0(298.15) = 0.000 kJ/mol)
    2.735_246_086_846_129e6,  // NO (h_f0(298.15) = +91.271 kJ/mol)
    3.330_424_525_651_852e7,  // N  (h_f0(298.15) = +472.680 kJ/mol)
    1.515_366_819_514_434e7,  // O  (h_f0(298.15) = +249.175 kJ/mol)
];

/// NASA/TP-2002-211556 9-coefficient polynomial tables for `[N2, O2, NO, N, O]`.
/// Each species has 3 contiguous intervals: `[200, 1000]`, `[1000, 6000]`, `[6000, 20000]` K.
pub const NASA9_SPECIES: [[Nasa9Interval; 3]; NUM_SPECIES] = [
    // 0: N2 (Ref-Elm. Gurvich 1978, NASA/TP-2002-211556)
    [
        Nasa9Interval {
            t_min: 200.0,
            t_max: 1000.0,
            a: [
                2.210_371_497e4,
                -3.818_461_82e2,
                6.082_738_36,
                -8.530_914_41e-3,
                1.384_646_189e-5,
                -9.625_793_62e-9,
                2.519_705_809e-12,
            ],
            b: [7.108_460_86e2, -1.076_003_744e1],
        },
        Nasa9Interval {
            t_min: 1000.0,
            t_max: 6000.0,
            a: [
                5.877_124_06e5,
                -2.239_249_073e3,
                6.066_949_22,
                -6.139_685_5e-4,
                1.491_806_679e-7,
                -1.923_105_485e-11,
                1.061_954_386e-15,
            ],
            b: [1.283_210_415e4, -1.586_640_027e1],
        },
        Nasa9Interval {
            t_min: 6000.0,
            t_max: 20000.0,
            a: [
                8.310_139_16e8,
                -6.420_733_54e5,
                2.020_264_635e2,
                -3.065_092_046e-2,
                2.486_903_333e-6,
                -9.705_954_11e-11,
                1.437_538_881e-15,
            ],
            b: [4.938_707_04e6, -1.672_099_74e3],
        },
    ],
    // 1: O2 (Ref-Elm. Gurvich 1989, NASA/TP-2002-211556)
    [
        Nasa9Interval {
            t_min: 200.0,
            t_max: 1000.0,
            a: [
                -3.425_563_42e4,
                4.847_000_97e2,
                1.119_010_961,
                4.293_889_24e-3,
                -6.836_300_52e-7,
                -2.023_372_7e-9,
                1.039_040_018e-12,
            ],
            b: [-3.391_454_87e3, 1.849_699_47e1],
        },
        Nasa9Interval {
            t_min: 1000.0,
            t_max: 6000.0,
            a: [
                -1.037_939_022e6,
                2.344_830_282e3,
                1.819_732_036,
                1.267_847_582e-3,
                -2.188_067_988e-7,
                2.053_719_572e-11,
                -8.193_467_05e-16,
            ],
            b: [-1.689_010_929e4, 1.738_716_506e1],
        },
        Nasa9Interval {
            t_min: 6000.0,
            t_max: 20000.0,
            a: [
                4.975_294_3e8,
                -2.866_106_874e5,
                6.690_352_25e1,
                -6.169_959_02e-3,
                3.016_396_027e-7,
                -7.421_416_6e-12,
                7.278_175_77e-17,
            ],
            b: [2.293_554_027e6, -5.530_621_61e2],
        },
    ],
    // 2: NO (Gurvich 1978, 1989, NASA/TP-2002-211556)
    [
        Nasa9Interval {
            t_min: 200.0,
            t_max: 1000.0,
            a: [
                -1.143_916_503e4,
                1.536_467_592e2,
                3.431_468_73,
                -2.668_592_368e-3,
                8.481_399_12e-6,
                -7.685_111_05e-9,
                2.386_797_655e-12,
            ],
            b: [9.098_214_41e3, 6.728_725_49],
        },
        Nasa9Interval {
            t_min: 1000.0,
            t_max: 6000.0,
            a: [
                2.239_018_716e5,
                -1.289_651_623e3,
                5.433_936_03,
                -3.656_034_9e-4,
                9.880_966_45e-8,
                -1.416_076_856e-11,
                9.380_184_62e-16,
            ],
            b: [1.750_317_656e4, -8.501_669_09],
        },
        Nasa9Interval {
            t_min: 6000.0,
            t_max: 20000.0,
            a: [
                -9.575_303_54e8,
                5.912_434_48e5,
                -1.384_566_826e2,
                1.694_339_403e-2,
                -1.007_351_096e-6,
                2.912_584_076e-11,
                -3.295_109_35e-16,
            ],
            b: [-4.677_501_24e6, 1.242_081_216e3],
        },
    ],
    // 3: N (Hf: Cox 1989; Moore 1975; Gordon 1999, NASA/TP-2002-211556)
    [
        Nasa9Interval {
            t_min: 200.0,
            t_max: 1000.0,
            a: [0.0, 0.0, 2.5, 0.0, 0.0, 0.0, 0.0],
            b: [5.610_463_78e4, 4.193_905_036],
        },
        Nasa9Interval {
            t_min: 1000.0,
            t_max: 6000.0,
            a: [
                8.876_501_38e4,
                -1.071_231_5e2,
                2.362_188_287,
                2.916_720_081e-4,
                -1.729_515_1e-7,
                4.012_657_88e-11,
                -2.677_227_571e-15,
            ],
            b: [5.697_351_33e4, 4.865_231_506],
        },
        Nasa9Interval {
            t_min: 6000.0,
            t_max: 20000.0,
            a: [
                5.475_181_05e8,
                -3.107_574_98e5,
                6.916_782_74e1,
                -6.847_988_13e-3,
                3.827_572_4e-7,
                -1.098_367_709e-11,
                1.277_986_024e-16,
            ],
            b: [2.550_585_618e6, -5.848_769_753e2],
        },
    ],
    // 4: O (D0(O2): Brix 1954; Moore 1976; Gordon 1999, NASA/TP-2002-211556)
    [
        Nasa9Interval {
            t_min: 200.0,
            t_max: 1000.0,
            a: [
                -7.953_611_3e3,
                1.607_177_787e2,
                1.966_226_438,
                1.013_670_31e-3,
                -1.110_415_423e-6,
                6.517_507_5e-10,
                -1.584_779_251e-13,
            ],
            b: [2.840_362_437e4, 8.404_241_82],
        },
        Nasa9Interval {
            t_min: 1000.0,
            t_max: 6000.0,
            a: [
                2.619_020_262e5,
                -7.298_722_03e2,
                3.317_177_27,
                -4.281_334_36e-4,
                1.036_104_594e-7,
                -9.438_304_33e-12,
                2.725_038_297e-16,
            ],
            b: [3.392_428_06e4, -6.679_585_35e-1],
        },
        Nasa9Interval {
            t_min: 6000.0,
            t_max: 20000.0,
            a: [
                1.779_004_264e8,
                -1.082_328_257e5,
                2.810_778_365e1,
                -2.975_232_262e-3,
                1.854_997_534e-7,
                -5.796_231_54e-12,
                7.191_720_164e-17,
            ],
            b: [8.890_942_63e5, -2.181_728_151e2],
        },
    ],
];

#[inline]
fn select_interval(s: usize, t: f64) -> &'static Nasa9Interval {
    let ivs = &NASA9_SPECIES[s];
    if t < 1000.0 {
        &ivs[0]
    } else if t < 6000.0 {
        &ivs[1]
    } else {
        &ivs[2]
    }
}

/// Dimensionless molar heat capacity `C_p°(T)/R_u` with linear extension
/// outside `[200, 20000] K`.
#[inline]
pub fn species_cp_over_r(s: usize, t: f64) -> f64 {
    if t <= 200.0 {
        NASA9_SPECIES[s][0].cp_over_r(200.0)
    } else if t >= 20000.0 {
        NASA9_SPECIES[s][2].cp_over_r(20000.0)
    } else {
        select_interval(s, t).cp_over_r(t)
    }
}

/// Specific heat at constant pressure `c_p,s(T)` [J/(kg·K)] from NASA9.
#[inline]
pub fn species_cp_nasa9(s: usize, t: f64) -> f64 {
    species_cp_over_r(s, t) * SPECIES_R[s]
}

/// Specific heat at constant volume `c_v,s(T)` [J/(kg·K)] from NASA9.
#[inline]
pub fn species_cv_nasa9(s: usize, t: f64) -> f64 {
    (species_cp_over_r(s, t) - 1.0) * SPECIES_R[s]
}

/// Specific enthalpy `h_s^{NASA9}(T)` [J/kg] (includes heat of formation at 298.15 K),
/// C¹-extended linearly below 200 K and above 20,000 K.
#[inline]
pub fn species_h_nasa9(s: usize, t: f64) -> f64 {
    let r_s = SPECIES_R[s];
    if t < 200.0 {
        let iv = &NASA9_SPECIES[s][0];
        let h_min = iv.h_over_rt(200.0) * r_s * 200.0;
        let cp_min = iv.cp_over_r(200.0) * r_s;
        h_min + cp_min * (t - 200.0)
    } else if t > 20000.0 {
        let iv = &NASA9_SPECIES[s][2];
        let h_max = iv.h_over_rt(20000.0) * r_s * 20000.0;
        let cp_max = iv.cp_over_r(20000.0) * r_s;
        h_max + cp_max * (t - 20000.0)
    } else {
        select_interval(s, t).h_over_rt(t) * r_s * t
    }
}

/// Specific internal energy `e_s^{NASA9}(T) = h_s^{NASA9}(T) - R_s T` [J/kg].
#[inline]
pub fn species_e_nasa9(s: usize, t: f64) -> f64 {
    species_h_nasa9(s, t) - SPECIES_R[s] * t
}

/// Dimensionless standard-state molar entropy `S°_s(T) / R_u` at `p° = 1 bar`.
#[inline]
pub fn species_s_over_r(s: usize, t: f64) -> f64 {
    if t < 200.0 {
        let iv = &NASA9_SPECIES[s][0];
        let s_min = iv.s_over_r(200.0);
        let cp_min = iv.cp_over_r(200.0);
        s_min + cp_min * (t.max(1.0) / 200.0).ln()
    } else if t > 20000.0 {
        let iv = &NASA9_SPECIES[s][2];
        let s_max = iv.s_over_r(20000.0);
        let cp_max = iv.cp_over_r(20000.0);
        s_max + cp_max * (t / 20000.0).ln()
    } else {
        select_interval(s, t).s_over_r(t)
    }
}

/// Dimensionless standard-state molar Gibbs free energy
/// `g°_s(T) / (R_u T) = H°_s(T)/(R_u T) - S°_s(T)/R_u` at `p° = 1 bar`.
#[inline]
pub fn species_g_over_rt(s: usize, t: f64) -> f64 {
    let h_over_rt = species_h_nasa9(s, t) / (SPECIES_R[s] * t);
    h_over_rt - species_s_over_r(s, t)
}

/// Harmonic-oscillator specific vibrational energy `e_v,s(T_v)` [J/kg].
/// Returns `0.0` for atomic species (`s >= NUM_DIATOMICS`).
#[inline]
pub fn species_ev(s: usize, tv: f64) -> f64 {
    if s >= NUM_DIATOMICS {
        return 0.0;
    }
    let theta = THETA_V[s];
    let x = theta / tv.max(1.0);
    if x > 700.0 {
        0.0
    } else {
        SPECIES_R[s] * theta / x.exp_m1()
    }
}

/// Derivative `de_v,s / dT_v = c_v,vib,s(T_v)` [J/(kg·K)].
/// Returns `0.0` for atomic species (`s >= NUM_DIATOMICS`).
#[inline]
pub fn species_cv_vib(s: usize, tv: f64) -> f64 {
    if s >= NUM_DIATOMICS {
        return 0.0;
    }
    let theta = THETA_V[s];
    let x = theta / tv.max(1.0);
    if x > 350.0 {
        0.0
    } else {
        let ex = x.exp();
        let denom = x.exp_m1();
        SPECIES_R[s] * x * x * ex / (denom * denom)
    }
}

/// Exact analytic inverse of `species_ev(s, tv)` for a single diatomic species `s < 3`.
#[inline]
pub fn tv_from_single_species_ev(s: usize, ev: f64) -> f64 {
    debug_assert!(s < NUM_DIATOMICS);
    if ev <= 0.0 {
        return 1.0;
    }
    let theta = THETA_V[s];
    theta / (1.0 + SPECIES_R[s] * theta / ev).ln()
}

/// Boltzmann electronic excitation energy `e_el,s(T_v)` [J/kg] for species `s`.
/// Smooth (`C^∞`), non-negative, and strictly increasing with `T_v`.
#[inline]
pub fn species_e_el(s: usize, tv: f64) -> f64 {
    let t_safe = tv.max(1.0);
    let inv_t = 1.0 / t_safe;
    let levels = ELECTRONIC_LEVELS[s];
    if levels[1].theta_k * inv_t >= 700.0 {
        return 0.0;
    }
    let mut z = levels[0].g;
    let mut s1 = 0.0;
    for lvl in &levels[1..] {
        let th = lvl.theta_k;
        let x = th * inv_t;
        if x >= 700.0 {
            break;
        }
        let w = lvl.g * (-x).exp();
        z += w;
        s1 += w * th;
    }
    SPECIES_R[s] * (s1 / z)
}

/// Derivative `de_el,s / dT_v = c_v,el,s(T_v)` [J/(kg·K)] (strictly positive
/// for all `T_v > 0` by Cauchy–Schwarz variance identity).
#[inline]
pub fn species_cv_el(s: usize, tv: f64) -> f64 {
    let t_safe = tv.max(1.0);
    let inv_t = 1.0 / t_safe;
    let levels = ELECTRONIC_LEVELS[s];
    if levels[1].theta_k * inv_t >= 700.0 {
        return 0.0;
    }
    let mut z = levels[0].g;
    let mut s1 = 0.0;
    let mut s2 = 0.0;
    for lvl in &levels[1..] {
        let th = lvl.theta_k;
        let x = th * inv_t;
        if x >= 700.0 {
            break;
        }
        let w = lvl.g * (-x).exp();
        let w_th = w * th;
        z += w;
        s1 += w_th;
        s2 += w_th * th;
    }
    let inv_z = 1.0 / z;
    let mean = s1 * inv_z;
    let var = (s2 * inv_z - mean * mean).max(0.0);
    SPECIES_R[s] * var * (inv_t * inv_t)
}

/// Combined vibro-electronic specific internal energy
/// `e_ve,s(T_v) = e_v,s(T_v) + e_el,s(T_v)` [J/kg].
///
/// Upper electronic levels with `theta_k / T_v >= x_ref + 50` (Boltzmann weight
/// `< 2e-22` relative to the leading excited mode, below `f64` precision) are
/// skipped early because `ELECTRONIC_LEVELS[s]` is ordered by increasing energy.
#[inline]
pub fn species_e_ve(s: usize, tv: f64) -> f64 {
    let t_safe = tv.max(1.0);
    let inv_t = 1.0 / t_safe;
    let r_s = SPECIES_R[s];
    let (e_v, x_ref) = if s < NUM_DIATOMICS {
        let theta = THETA_V[s];
        let x = theta * inv_t;
        let e = if x > 700.0 {
            0.0
        } else {
            r_s * theta / x.exp_m1()
        };
        (e, x)
    } else {
        (0.0, ELECTRONIC_LEVELS[s][1].theta_k * inv_t)
    };

    let levels = ELECTRONIC_LEVELS[s];
    let x_limit = (x_ref + 50.0).min(700.0);
    if levels[1].theta_k * inv_t >= x_limit {
        return e_v;
    }

    let mut z = levels[0].g;
    let mut s1 = 0.0;
    for lvl in &levels[1..] {
        let th = lvl.theta_k;
        let x = th * inv_t;
        if x >= x_limit {
            break;
        }
        let w = lvl.g * (-x).exp();
        z += w;
        s1 += w * th;
    }
    e_v + r_s * (s1 / z)
}

/// Derivative `de_ve,s / dT_v = c_v,vib,s(T_v) + c_v,el,s(T_v)` [J/(kg·K)].
#[inline]
pub fn species_cv_ve(s: usize, tv: f64) -> f64 {
    species_e_ve_and_cv_ve(s, tv).1
}

/// Fused evaluation of `(e_ve,s(T_v), c_v,ve,s(T_v))` [J/kg, J/(kg·K)] in a
/// single pass over the vibrational mode and spectroscopic electronic levels.
///
/// Shares the `exp()` evaluations between energy and heat capacity and skips
/// upper electronic levels whose Boltzmann weight is `< exp(-50) ~ 2e-22`
/// relative to the leading excited mode (below IEEE-754 `f64` precision).
#[inline]
pub fn species_e_ve_and_cv_ve(s: usize, tv: f64) -> (f64, f64) {
    let t_safe = tv.max(1.0);
    let inv_t = 1.0 / t_safe;
    let r_s = SPECIES_R[s];

    let (e_v, cv_v, x_ref) = if s < NUM_DIATOMICS {
        let theta = THETA_V[s];
        let x = theta * inv_t;
        if x > 700.0 {
            (0.0, 0.0, x)
        } else {
            let denom = x.exp_m1();
            let inv_d = 1.0 / denom;
            let e = r_s * theta * inv_d;
            let cv = if x > 350.0 {
                0.0
            } else {
                r_s * x * x * (denom + 1.0) * (inv_d * inv_d)
            };
            (e, cv, x)
        }
    } else {
        (0.0, 0.0, ELECTRONIC_LEVELS[s][1].theta_k * inv_t)
    };

    let levels = ELECTRONIC_LEVELS[s];
    let x_limit = (x_ref + 50.0).min(700.0);
    if levels[1].theta_k * inv_t >= x_limit {
        return (e_v, cv_v);
    }

    let mut z = levels[0].g;
    let mut s1 = 0.0;
    let mut s2 = 0.0;
    for lvl in &levels[1..] {
        let th = lvl.theta_k;
        let x = th * inv_t;
        if x >= x_limit {
            break;
        }
        let w = lvl.g * (-x).exp();
        let w_th = w * th;
        z += w;
        s1 += w_th;
        s2 += w_th * th;
    }

    let inv_z = 1.0 / z;
    let mean = s1 * inv_z;
    let var = (s2 * inv_z - mean * mean).max(0.0);
    let e_el = r_s * mean;
    let cv_el = r_s * var * (inv_t * inv_t);
    (e_v + e_el, cv_v + cv_el)
}

/// Specific translational-rotational plus formation internal energy
/// `e_tr,s(T) = c_v,tr,s * T + e_0,s` [J/kg] (Park 1993; Gnoffo et al. 1989).
#[inline]
pub fn species_e_tr(s: usize, t: f64) -> f64 {
    SPECIES_CV_TR[s] * t + SPECIES_E0[s]
}

/// Derivative `de_tr,s / dT = c_v,tr,s` [J/(kg·K)] (`2.5 R_s` diatomic, `1.5 R_s` atomic).
#[inline]
pub fn species_cv_tr(s: usize, _t: f64) -> f64 {
    SPECIES_CV_TR[s]
}

/// Two-temperature species specific internal energy
/// `e_s(T, T_v) = e_tr,s(T) + e_ve,s(T_v)` [J/kg].
#[inline]
pub fn species_e_2t(s: usize, t: f64, tv: f64) -> f64 {
    species_e_tr(s, t) + species_e_ve(s, tv)
}

/// Total density `rho = sum_s rho_s` [kg/m³].
#[inline]
pub fn mixture_density(rho_s: &[f64; NUM_SPECIES]) -> f64 {
    rho_s[0] + rho_s[1] + rho_s[2] + rho_s[3] + rho_s[4]
}

/// Mixture pressure `p = sum_s rho_s R_s T` [Pa] (Dalton's law).
#[inline]
pub fn mixture_pressure(rho_s: &[f64; NUM_SPECIES], t: f64) -> f64 {
    let mut sum_rho_r = 0.0;
    for s in 0..NUM_SPECIES {
        sum_rho_r += rho_s[s] * SPECIES_R[s];
    }
    sum_rho_r * t
}

/// Relative density cutoff below which trace species (`rho_s <= RHO_TRACE_REL * rho`)
/// are skipped in mixture vibro-electronic sums and `invert_tv`.
/// `1e-20` is 4 orders of magnitude below `f64` machine epsilon while skipping
/// `0.0` and numerical floor species (e.g. `1e-143`) in frozen/freestream cells.
const RHO_TRACE_REL: f64 = 1e-20;

/// Mixture electronic excitation energy density `rho e_el = sum_s rho_s e_el,s(T_v)` [J/m³].
#[inline]
pub fn mixture_rho_e_el(rho_s: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    let rho_total = mixture_density(rho_s);
    if rho_total <= 0.0 {
        return 0.0;
    }
    let rho_cut = RHO_TRACE_REL * rho_total;
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        let rs = rho_s[s];
        if rs > rho_cut {
            acc += rs * species_e_el(s, tv);
        }
    }
    acc
}

#[inline]
fn mixture_rho_e_ve_cut(rho_s: &[f64; NUM_SPECIES], tv: f64, rho_cut: f64) -> f64 {
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        let rs = rho_s[s];
        if rs > rho_cut {
            acc += rs * species_e_ve(s, tv);
        }
    }
    acc
}

#[inline]
fn mixture_rho_e_and_cv_ve_cut(rho_s: &[f64; NUM_SPECIES], tv: f64, rho_cut: f64) -> (f64, f64) {
    let mut e_acc = 0.0;
    let mut cv_acc = 0.0;
    for s in 0..NUM_SPECIES {
        let rs = rho_s[s];
        if rs > rho_cut {
            let (e_s, cv_s) = species_e_ve_and_cv_ve(s, tv);
            e_acc += rs * e_s;
            cv_acc += rs * cv_s;
        }
    }
    (e_acc, cv_acc)
}

/// Fused evaluation of `(mixture_rho_e_ve, mixture_rho_cv_ve)` [J/m³, J/(m³·K)]
/// in a single pass, skipping trace species with `rho_s <= 1e-20 * rho_total`.
#[inline]
pub fn mixture_rho_e_and_cv_ve(rho_s: &[f64; NUM_SPECIES], tv: f64) -> (f64, f64) {
    let rho_total = mixture_density(rho_s);
    if rho_total <= 0.0 {
        return (0.0, 0.0);
    }
    mixture_rho_e_and_cv_ve_cut(rho_s, tv, RHO_TRACE_REL * rho_total)
}

/// Mixture vibro-electronic energy density `rho e_ve = sum_s rho_s e_ve,s(T_v)` [J/m³].
#[inline]
pub fn mixture_rho_e_ve(rho_s: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    let rho_total = mixture_density(rho_s);
    if rho_total <= 0.0 {
        return 0.0;
    }
    mixture_rho_e_ve_cut(rho_s, tv, RHO_TRACE_REL * rho_total)
}

/// Mixture vibro-electronic heat capacity density `sum_s rho_s c_v,ve,s(T_v)` [J/(m³·K)].
#[inline]
pub fn mixture_rho_cv_ve(rho_s: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    mixture_rho_e_and_cv_ve(rho_s, tv).1
}

/// Mixture vibro-electronic energy density `rho e_ve = sum_s rho_s (e_v,s(T_v) + e_el,s(T_v))` [J/m³].
/// Alias for [`mixture_rho_e_ve`] retained for API compatibility.
#[inline]
pub fn mixture_rho_ev(rho_s: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    mixture_rho_e_ve(rho_s, tv)
}

/// Mixture vibro-electronic heat capacity density `sum_s rho_s c_v,ve,s(T_v)` [J/(m³·K)].
/// Alias for [`mixture_rho_cv_ve`] retained for API compatibility.
#[inline]
pub fn mixture_rho_cv_v(rho_s: &[f64; NUM_SPECIES], tv: f64) -> f64 {
    mixture_rho_cv_ve(rho_s, tv)
}

/// Mixture translational-rotational-formation internal energy density [J/m³].
#[inline]
pub fn mixture_rho_e_tr(rho_s: &[f64; NUM_SPECIES], t: f64) -> f64 {
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        acc += rho_s[s] * species_e_tr(s, t);
    }
    acc
}

/// Mixture translational-rotational heat capacity density [J/(m³·K)].
#[inline]
pub fn mixture_rho_cv_tr(rho_s: &[f64; NUM_SPECIES], t: f64) -> f64 {
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        acc += rho_s[s] * species_cv_tr(s, t);
    }
    acc
}

/// Mixture total internal energy density `rho e = rho e_tr(T) + rho e_ve(T_v)` [J/m³].
#[inline]
pub fn mixture_rho_e_total(rho_s: &[f64; NUM_SPECIES], t: f64, tv: f64) -> f64 {
    mixture_rho_e_tr(rho_s, t) + mixture_rho_e_ve(rho_s, tv)
}

/// Mixture 1-T NASA9 internal energy density `sum_s rho_s e_s^{NASA9}(T)` [J/m³].
#[inline]
pub fn mixture_rho_e_nasa9(rho_s: &[f64; NUM_SPECIES], t: f64) -> f64 {
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        acc += rho_s[s] * species_e_nasa9(s, t);
    }
    acc
}

/// Mixture 1-T NASA9 heat capacity density `sum_s rho_s c_v,s^{NASA9}(T)` [J/(m³·K)].
#[inline]
pub fn mixture_rho_cv_nasa9(rho_s: &[f64; NUM_SPECIES], t: f64) -> f64 {
    let mut acc = 0.0;
    for s in 0..NUM_SPECIES {
        acc += rho_s[s] * species_cv_nasa9(s, t);
    }
    acc
}

/// Elemental densities `(rho_N_elem, rho_O_elem)` [kg/m³] conserved by all reactions.
#[inline]
pub fn elemental_densities(rho_s: &[f64; NUM_SPECIES]) -> (f64, f64) {
    let mut moles_n = 0.0;
    let mut moles_o = 0.0;
    for s in 0..NUM_SPECIES {
        let c_s = rho_s[s] * INV_MOLAR_MASS[s];
        moles_n += ELEM_N[s] * c_s;
        moles_o += ELEM_O[s] * c_s;
    }
    (moles_n * M_ATOM_N, moles_o * M_ATOM_O)
}

#[inline]
fn mixture_rho_e_and_cv_ve_cut_with_species(
    rho_s: &[f64; NUM_SPECIES],
    tv: f64,
    rho_cut: f64,
) -> (f64, f64, [f64; NUM_SPECIES]) {
    let mut e_acc = 0.0;
    let mut cv_acc = 0.0;
    let mut e_sp = [-1.0_f64; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        let rs = rho_s[s];
        if rs > rho_cut {
            let (e_s, cv_s) = species_e_ve_and_cv_ve(s, tv);
            e_sp[s] = e_s;
            e_acc += rs * e_s;
            cv_acc += rs * cv_s;
        }
    }
    (e_acc, cv_acc, e_sp)
}

/// Invert `mixture_rho_e_ve(rho_s, tv) == rho_ev_target` for `T_v` [K] and
/// also return per-species `e_ve,s(T_v)` for every non-trace species evaluated
/// on the final iteration (`-1.0` sentinel for skipped trace species).
#[inline]
pub fn invert_tv_with_species_e_ve(
    rho_s: &[f64; NUM_SPECIES],
    rho_ev_target: f64,
    tv_guess: f64,
) -> (f64, [f64; NUM_SPECIES]) {
    let rho_total = mixture_density(rho_s);
    if rho_total <= 1e-30 {
        return (tv_guess.max(100.0), [-1.0; NUM_SPECIES]);
    }
    if rho_ev_target <= 0.0 {
        return (50.0, [-1.0; NUM_SPECIES]);
    }

    let rho_cut = RHO_TRACE_REL * rho_total;
    let tol_f = 1e-15 * rho_ev_target.max(1e-30);
    let tol_t = 1e-15 * tv_guess.abs().max(1.0);

    let mut t_lo = 0.0_f64;
    let mut t_hi = f64::INFINITY;
    let mut tv = tv_guess.clamp(1.0, 1e7);

    for _ in 0..8 {
        let (e_ve, cv_ve, e_sp) = mixture_rho_e_and_cv_ve_cut_with_species(rho_s, tv, rho_cut);
        let f = e_ve - rho_ev_target;
        if f.abs() <= tol_f {
            return (tv, e_sp);
        }
        if f < 0.0 {
            if tv > t_lo {
                t_lo = tv;
            }
        } else if tv < t_hi {
            t_hi = tv;
        }
        if cv_ve <= 1e-30 {
            break;
        }
        let cand = tv - f / cv_ve;
        if !(cand > 1.0 && cand < 1e7) {
            break;
        }
        if t_lo > 0.0 && cand <= t_lo {
            break;
        }
        if t_hi.is_finite() && cand >= t_hi {
            break;
        }
        if (cand - tv).abs() <= tol_t.max(1e-15 * tv) {
            return (cand, e_sp);
        }
        tv = cand;
    }

    if t_lo <= 0.0 {
        t_lo = tv.min(50.0);
        while t_lo > 1.0 && mixture_rho_e_ve_cut(rho_s, t_lo, rho_cut) > rho_ev_target {
            t_hi = t_hi.min(t_lo);
            t_lo = (0.5 * t_lo).max(1.0);
        }
        if t_lo <= 1.0 && mixture_rho_e_ve_cut(rho_s, 1.0, rho_cut) >= rho_ev_target {
            return (1.0, [-1.0; NUM_SPECIES]);
        }
    }
    if !t_hi.is_finite() {
        t_hi = tv.max(50_000.0);
        while t_hi < 1e7 && mixture_rho_e_ve_cut(rho_s, t_hi, rho_cut) < rho_ev_target {
            t_lo = t_lo.max(t_hi);
            t_hi = (2.0 * t_hi).min(1e7);
        }
    }

    if !(tv > t_lo && tv < t_hi) {
        tv = 0.5 * (t_lo + t_hi);
    }
    let mut last_sp = [-1.0; NUM_SPECIES];
    for _ in 0..64 {
        let (e_ve, cv_ve, e_sp) = mixture_rho_e_and_cv_ve_cut_with_species(rho_s, tv, rho_cut);
        last_sp = e_sp;
        let f = e_ve - rho_ev_target;
        if f.abs() <= tol_f {
            return (tv, e_sp);
        }
        if f < 0.0 {
            t_lo = tv;
        } else {
            t_hi = tv;
        }
        let next = if cv_ve > 1e-30 {
            let cand = tv - f / cv_ve;
            if cand > t_lo && cand < t_hi {
                cand
            } else {
                0.5 * (t_lo + t_hi)
            }
        } else {
            0.5 * (t_lo + t_hi)
        };
        if (next - tv).abs() <= 1e-15 * tv.max(1.0) {
            return (next, e_sp);
        }
        tv = next;
    }
    (tv, last_sp)
}

/// Invert `mixture_rho_e_ve(rho_s, tv) == rho_ev_target` for `T_v` [K] via
/// fast-path Newton-Raphson from `tv_guess` with lazy bracketing and
/// safeguarded Newton-bisection fallback.
///
/// Uses fused `(e_ve, cv_ve)` evaluation and skips trace species
/// (`rho_s <= 1e-20 * rho_total`). Works for any non-empty mixture of
/// diatomics and/or atoms because electronic excitation `e_el,s(T_v)` is
/// smooth and strictly increasing for all 5 species.
#[inline]
pub fn invert_tv(rho_s: &[f64; NUM_SPECIES], rho_ev_target: f64, tv_guess: f64) -> f64 {
    invert_tv_with_species_e_ve(rho_s, rho_ev_target, tv_guess).0
}

/// Invert `mixture_rho_e_tr(rho_s, t) == rho_e_tr_target` for `T` [K].
///
/// Because `e_tr,s(T) = c_v,tr,s * T + e_0,s` is linear in `T`, this inversion
/// is exact in closed form with zero polynomial-knot discontinuity.
#[inline]
pub fn invert_t(rho_s: &[f64; NUM_SPECIES], rho_e_tr_target: f64, _t_guess: f64) -> f64 {
    let mut rho_cv = 0.0;
    let mut rho_e0 = 0.0;
    for s in 0..NUM_SPECIES {
        rho_cv += rho_s[s] * SPECIES_CV_TR[s];
        rho_e0 += rho_s[s] * SPECIES_E0[s];
    }
    if rho_cv <= 1e-30 {
        return 100.0;
    }
    ((rho_e_tr_target - rho_e0) / rho_cv).max(1.0)
}

/// Invert thermal-equilibrium internal energy `mixture_rho_e_total(rho_s, t, t) == rho_e_target`
/// for `T = T_v` [K]. Smooth across all temperatures with no NASA9 knot jump.
#[inline]
pub fn invert_t_equilibrium(rho_s: &[f64; NUM_SPECIES], rho_e_target: f64, t_guess: f64) -> f64 {
    let rho_total = mixture_density(rho_s);
    if rho_total <= 1e-30 {
        return t_guess.max(100.0);
    }
    let rho_cut = RHO_TRACE_REL * rho_total;
    let mut rho_cv_tr = 0.0;
    let mut rho_e0 = 0.0;
    for s in 0..NUM_SPECIES {
        rho_cv_tr += rho_s[s] * SPECIES_CV_TR[s];
        rho_e0 += rho_s[s] * SPECIES_E0[s];
    }
    let scale = rho_e_target.abs().max(1.0);
    let tol_f = 1e-14 * scale;

    // Fast path: Newton from t_guess using fused (e_ve, cv_ve)
    let mut t_lo = 0.0_f64;
    let mut t_hi = f64::INFINITY;
    let mut t = t_guess.clamp(1.0, 1e7);
    for _ in 0..8 {
        let (e_ve, cv_ve) = mixture_rho_e_and_cv_ve_cut(rho_s, t, rho_cut);
        let f = (rho_cv_tr * t + rho_e0 + e_ve) - rho_e_target;
        if f.abs() <= tol_f {
            return t;
        }
        if f < 0.0 {
            if t > t_lo {
                t_lo = t;
            }
        } else if t < t_hi {
            t_hi = t;
        }
        let df = rho_cv_tr + cv_ve;
        if df <= 1e-30 {
            break;
        }
        let cand = t - f / df;
        if !(cand > 1.0 && cand < 1e7) {
            break;
        }
        if t_lo > 0.0 && cand <= t_lo {
            break;
        }
        if t_hi.is_finite() && cand >= t_hi {
            break;
        }
        if (cand - t).abs() <= 1e-14 * t.max(1.0) {
            return cand;
        }
        t = cand;
    }

    // Fallback: lazy bracketing + safeguarded Newton-bisection
    if t_lo <= 0.0 {
        t_lo = t.min(50.0);
        while t_lo > 1.0
            && (rho_cv_tr * t_lo + rho_e0 + mixture_rho_e_ve_cut(rho_s, t_lo, rho_cut))
                > rho_e_target
        {
            t_hi = t_hi.min(t_lo);
            t_lo = (0.5 * t_lo).max(1.0);
        }
    }
    if !t_hi.is_finite() {
        t_hi = t.max(50_000.0);
        while t_hi < 1e7
            && (rho_cv_tr * t_hi + rho_e0 + mixture_rho_e_ve_cut(rho_s, t_hi, rho_cut))
                < rho_e_target
        {
            t_lo = t_lo.max(t_hi);
            t_hi = (2.0 * t_hi).min(1e7);
        }
    }
    if !(t > t_lo && t < t_hi) {
        t = 0.5 * (t_lo + t_hi);
    }
    for _ in 0..64 {
        let (e_ve, cv_ve) = mixture_rho_e_and_cv_ve_cut(rho_s, t, rho_cut);
        let f = (rho_cv_tr * t + rho_e0 + e_ve) - rho_e_target;
        if f.abs() <= tol_f {
            return t;
        }
        if f < 0.0 {
            t_lo = t;
        } else {
            t_hi = t;
        }
        let df = rho_cv_tr + cv_ve;
        let next = if df > 1e-30 {
            let cand = t - f / df;
            if cand > t_lo && cand < t_hi {
                cand
            } else {
                0.5 * (t_lo + t_hi)
            }
        } else {
            0.5 * (t_lo + t_hi)
        };
        if (next - t).abs() <= 1e-14 * t.max(1.0) {
            return next;
        }
        t = next;
    }
    t
}
