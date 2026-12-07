//! Thermally perfect gas equation of state using NASA Glenn 9-coefficient
//! polynomials (`cp(T)`, `h(T)`, `s°(T)`).
//!
//! # Primary source
//!
//! B. J. McBride, M. J. Zehe, and S. Gordon, *NASA Glenn Coefficients for
//! Calculating Thermodynamic Properties of Individual Species*,
//! **NASA/TP-2002-211556** (September 2002), NTRS `20020085330`.
//!
//! Equations (1)–(3), p. 2, give the dimensionless molar thermodynamic
//! functions on each temperature interval `[T_min, T_max]`:
//!
//! ```text
//! C_p°(T) / R   =  a1 T^-2 + a2 T^-1 + a3 + a4 T + a5 T^2 + a6 T^3 + a7 T^4
//! H°(T) / (R T) = -a1 T^-2 + a2 ln(T)/T + a3 + a4 T/2 + a5 T^2/3
//!                 + a6 T^3/4 + a7 T^4/5 + b1 / T
//! S°(T) / R     = -a1/(2 T^2) - a2/T + a3 ln(T) + a4 T + a5 T^2/2
//!                 + a6 T^3/3 + a7 T^4/4 + b2
//! ```
//!
//! Fundamental constants from Appendix A (p. 7): universal gas constant
//! `R_u = 8.314510 J/(mol·K)`.
//!
//! Frozen-composition dry air (`Air`) coefficients from Appendix D (p. 284):
//! `Mole%: N2 78.084, O2 20.9476, Ar 0.9365, CO2 0.0319` (`Gordon, 1982`),
//! molar mass `M = 28.9651159 g/mol`, valid over `200 K – 6000 K` in two
//! intervals (`200–1000 K` and `1000–6000 K`), with `Δ_f H°(298.15) = -125.530 J/mol`
//! and `H°(298.15) - H°(0) = 8649.264 J/mol`.
//!
//! # Sensible enthalpy zero and out-of-range extension
//!
//! NASA's assigned enthalpy `H°(T)` includes `Δ_f H°(298.15)` and is negative
//! below ~300 K for `Air`. For a single-species frozen-composition compressible
//! flow solver, the energy zero is an arbitrary constant shift in `e(T)` because
//! `∂(ρE)/∂t + ∇·((ρE + p)u) = 0` is invariant under `e -> e + C`.
//!
//! We shift `h(T)` by a single species-wide constant `h_offset` so that, when
//! extended linearly with constant `c_p(T_min)` for `T < T_min`,
//! `h(0) = 0` and `e(0) = 0` identically, while remaining `C¹`-continuous at
//! `T_min` and `T_max` (where `T > T_max` extends linearly with constant
//! `c_p(T_max)`). This guarantees:
//!
//! 1. All enthalpy differences `h(T2) - h(T1)` for `T1, T2 ∈ [T_min, T_max]`
//!    reproduce NASA/TP-2002-211556 to machine precision.
//! 2. `e(T) > 0 ⇔ T > 0 ⇔ p > 0` for `ρ > 0`, so positivity checks on `(ρ, p)`
//!    catch negative internal energy cleanly without ever clamping or hiding a
//!    non-physical state.
//! 3. `de/dT = c_v(T) > 0` everywhere, so Newton inversion `e(T) = e_target`
//!    has a unique root and converges quadratically in 3–5 iterations.

use cfd_state::{ConsVar, PrimVar};

use crate::Eos;

/// Universal gas constant from NASA/TP-2002-211556, Appendix A (p. 7)
/// [J/(mol·K)].
pub const R_UNIVERSAL_NASA: f64 = 8.314510;

/// One temperature sub-interval `[t_min, t_max]` of a NASA Glenn 9-coefficient
/// polynomial (McBride, Zehe & Gordon, NASA/TP-2002-211556, Eqs. 1–3).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nasa9Interval {
    /// Lower bound of the polynomial interval [K].
    pub t_min: f64,
    /// Upper bound of the polynomial interval [K].
    pub t_max: f64,
    /// Coefficients `[a1, a2, a3, a4, a5, a6, a7]` for `C_p°(T)/R`.
    pub a: [f64; 7],
    /// Integration constants `[b1, b2]` for `H°(T)/(RT)` and `S°(T)/R`.
    pub b: [f64; 2],
}

impl Nasa9Interval {
    /// Dimensionless heat capacity `C_p°(T) / R`, Eq. (1).
    #[inline]
    pub fn cp_over_r(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, a6, a7] = self.a;
        let inv_t = 1.0 / t;
        let inv_t2 = inv_t * inv_t;
        a1 * inv_t2 + a2 * inv_t + a3 + t * (a4 + t * (a5 + t * (a6 + t * a7)))
    }

    /// Dimensionless assigned enthalpy `H°(T) / (R T)`, Eq. (2).
    #[inline]
    pub fn h_over_rt(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, a6, a7] = self.a;
        let b1 = self.b[0];
        let inv_t = 1.0 / t;
        let inv_t2 = inv_t * inv_t;
        -a1 * inv_t2
            + (a2 * t.ln() + b1) * inv_t
            + a3
            + t * (0.5 * a4
                + t * ((1.0 / 3.0) * a5 + t * (0.25 * a6 + t * (0.2 * a7))))
    }

    /// Dimensionless standard-state entropy `S°(T) / R`, Eq. (3).
    #[inline]
    pub fn s_over_r(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, a6, a7] = self.a;
        let b2 = self.b[1];
        let inv_t = 1.0 / t;
        let inv_t2 = inv_t * inv_t;
        -0.5 * a1 * inv_t2
            - a2 * inv_t
            + a3 * t.ln()
            + t * (a4 + t * (0.5 * a5 + t * ((1.0 / 3.0) * a6 + t * (0.25 * a7))))
            + b2
    }
}

/// Thermally perfect ideal gas (`p = ρ R T`, `c_p = c_p(T)`, `h = h(T)`).
///
/// Built from piecewise NASA Glenn 9-coefficient polynomials
/// ([`Nasa9Interval`]). Default air composition is [`ThermallyPerfectGas::air`],
/// using the frozen-composition `Air` entry from NASA/TP-2002-211556 (p. 284).
#[derive(Debug, Clone)]
pub struct ThermallyPerfectGas {
    name: String,
    /// Molar mass [kg/mol].
    molar_mass: f64,
    /// Universal gas constant [J/(mol·K)].
    r_universal: f64,
    /// Specific gas constant `R = R_u / M` [J/(kg·K)].
    r_gas: f64,
    /// Contiguous temperature intervals sorted by `t_min`.
    intervals: Vec<Nasa9Interval>,
    /// Lowest tabulated temperature `intervals[0].t_min` [K].
    t_min: f64,
    /// Highest tabulated temperature `intervals.last().t_max` [K].
    t_max: f64,
    /// `c_p(t_min)` [J/(kg·K)], cached for `T < t_min` extension.
    cp_min: f64,
    /// `c_v(t_min)` [J/(kg·K)], cached for `T < t_min` extension.
    cv_min: f64,
    /// `c_p(t_max)` [J/(kg·K)], cached for `T > t_max` extension.
    cp_max: f64,
    /// `c_v(t_max)` [J/(kg·K)], cached for `T > t_max` extension.
    cv_max: f64,
    /// Constant specific enthalpy shift [J/kg] so `h(0) = 0` under constant-`c_p(t_min)` extension.
    h_offset: f64,
    /// Sensible internal energy at `t_min` [J/kg] (`= cv_min * t_min`).
    e_min: f64,
    /// Sensible internal energy at `t_max` [J/kg].
    e_max: f64,
    /// Sensible enthalpy at `t_min` [J/kg] (`= cp_min * t_min`).
    h_min: f64,
    /// Sensible enthalpy at `t_max` [J/kg].
    h_max: f64,
    /// Reference `c_v(298.15 K)` [J/(kg·K)] for Newton initial guess.
    cv_ref: f64,
    /// Reference `c_p(298.15 K)` [J/(kg·K)] for Newton initial guess.
    cp_ref: f64,
}

impl ThermallyPerfectGas {
    /// Construct a thermally perfect gas from sorted, contiguous NASA-9
    /// polynomial intervals, molar mass [kg/mol], and universal gas constant
    /// [J/(mol·K)].
    ///
    /// # Panics
    /// Panics if `intervals` is empty, `molar_mass <= 0`, `r_universal <= 0`,
    /// any interval has `t_min <= 0` or `t_max <= t_min`, or `c_v <= 0` at the
    /// interval bounds.
    pub fn from_nasa9(
        name: impl Into<String>,
        molar_mass: f64,
        r_universal: f64,
        intervals: Vec<Nasa9Interval>,
    ) -> Self {
        assert!(!intervals.is_empty(), "ThermallyPerfectGas needs at least one NASA-9 interval");
        assert!(molar_mass > 0.0 && molar_mass.is_finite(), "molar_mass must be positive");
        assert!(r_universal > 0.0 && r_universal.is_finite(), "r_universal must be positive");
        for (idx, iv) in intervals.iter().enumerate() {
            assert!(
                iv.t_min > 0.0 && iv.t_max > iv.t_min,
                "invalid NASA-9 interval {idx}: [{}, {}]",
                iv.t_min,
                iv.t_max
            );
            if idx > 0 {
                let prev = &intervals[idx - 1];
                assert!(
                    (iv.t_min - prev.t_max).abs() <= 1e-6 * prev.t_max,
                    "NASA-9 intervals must be contiguous: prev.t_max={} != iv.t_min={}",
                    prev.t_max,
                    iv.t_min
                );
            }
        }

        let r_gas = r_universal / molar_mass;
        let first = &intervals[0];
        let last = intervals.last().unwrap();
        let t_min = first.t_min;
        let t_max = last.t_max;

        let cp_min = first.cp_over_r(t_min) * r_gas;
        let cv_min = cp_min - r_gas;
        assert!(cv_min > 0.0, "c_v(t_min) must be positive, got {cv_min}");

        let cp_max = last.cp_over_r(t_max) * r_gas;
        let cv_max = cp_max - r_gas;
        assert!(cv_max > 0.0, "c_v(t_max) must be positive, got {cv_max}");

        // Shift NASA assigned specific enthalpy so that the linear extension
        // below `t_min` passes through h(0) = 0 and matches C¹ at `t_min`.
        let h_nasa_min = first.h_over_rt(t_min) * r_gas * t_min;
        let h_min = cp_min * t_min;
        let h_offset = h_min - h_nasa_min;

        let h_nasa_max = last.h_over_rt(t_max) * r_gas * t_max;
        let h_max = h_nasa_max + h_offset;
        let e_min = cv_min * t_min;
        let e_max = h_max - r_gas * t_max;

        let t_ref = 298.15_f64.clamp(t_min, t_max);
        let iv_ref = intervals
            .iter()
            .find(|iv| t_ref <= iv.t_max)
            .unwrap_or(last);
        let cp_ref = iv_ref.cp_over_r(t_ref) * r_gas;
        let cv_ref = cp_ref - r_gas;

        Self {
            name: name.into(),
            molar_mass,
            r_universal,
            r_gas,
            intervals,
            t_min,
            t_max,
            cp_min,
            cv_min,
            cp_max,
            cv_max,
            h_offset,
            e_min,
            e_max,
            h_min,
            h_max,
            cv_ref,
            cp_ref,
        }
    }

    /// Frozen-composition dry air from **NASA/TP-2002-211556** (McBride, Zehe &
    /// Gordon, Sept. 2002), Appendix D, p. 284 (`Air`, `Mole%: N2 78.084, O2
    /// 20.9476, Ar 0.9365, CO2 0.0319`, `M = 28.9651159 g/mol`, valid `200–6000 K`).
    pub fn air() -> Self {
        let intervals = vec![
            // 200.000 - 1000.000 K (NASA/TP-2002-211556, p. 284)
            Nasa9Interval {
                t_min: 200.0,
                t_max: 1000.0,
                a: [
                    1.009950160e4,
                    -1.968275610e2,
                    5.009155110e0,
                    -5.761013730e-3,
                    1.066859930e-5,
                    -7.940297970e-9,
                    2.185231910e-12,
                ],
                b: [-1.767967310e2, -3.921504225e0],
            },
            // 1000.000 - 6000.000 K (NASA/TP-2002-211556, p. 284)
            Nasa9Interval {
                t_min: 1000.0,
                t_max: 6000.0,
                a: [
                    2.415214430e5,
                    -1.257874600e3,
                    5.144558670e0,
                    -2.138541790e-4,
                    7.065227840e-8,
                    -1.071483490e-11,
                    6.577800150e-16,
                ],
                b: [6.462263190e3, -8.147411905e0],
            },
        ];
        Self::from_nasa9("Air (NASA TP-2002-211556)", 28.9651159e-3, R_UNIVERSAL_NASA, intervals)
    }

    /// Construct a constant-`c_p` [`ThermallyPerfectGas`] equivalent to a
    /// calorically perfect gas with ratio `gamma` and specific gas constant
    /// `r_gas` [J/(kg·K)]. Useful for verifying the calorically-perfect limit.
    pub fn constant_cp(gamma: f64, r_gas: f64) -> Self {
        assert!(gamma > 1.0 && gamma.is_finite());
        assert!(r_gas > 0.0 && r_gas.is_finite());
        let cp_over_r = gamma / (gamma - 1.0);
        let molar_mass = R_UNIVERSAL_NASA / r_gas;
        let intervals = vec![Nasa9Interval {
            t_min: 200.0,
            t_max: 6000.0,
            a: [0.0, 0.0, cp_over_r, 0.0, 0.0, 0.0, 0.0],
            b: [0.0, 0.0],
        }];
        Self::from_nasa9("Constant-cp gas", molar_mass, R_UNIVERSAL_NASA, intervals)
    }

    /// Species/mixture name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Molar mass [kg/mol].
    #[inline]
    pub fn molar_mass(&self) -> f64 {
        self.molar_mass
    }

    /// Universal gas constant [J/(mol·K)].
    #[inline]
    pub fn r_universal(&self) -> f64 {
        self.r_universal
    }

    /// Tabulated temperature bounds `(t_min, t_max)` [K].
    #[inline]
    pub fn temperature_bounds(&self) -> (f64, f64) {
        (self.t_min, self.t_max)
    }

    /// Select the NASA-9 interval containing `t` (clamped to first/last).
    #[inline]
    fn interval_for(&self, t: f64) -> &Nasa9Interval {
        for iv in &self.intervals {
            if t <= iv.t_max {
                return iv;
            }
        }
        self.intervals.last().unwrap()
    }

    /// NASA assigned molar enthalpy `H°(T)` [J/mol] (including `Δ_f H°(298.15)`),
    /// directly from Eq. (2) of NASA/TP-2002-211556.
    pub fn nasa_molar_enthalpy(&self, t: f64) -> f64 {
        let iv = self.interval_for(t);
        iv.h_over_rt(t) * self.r_universal * t
    }

    /// Specific standard-state entropy `s°(T)` [J/(kg·K)] at the reference
    /// pressure (1 bar), from Eq. (3) of NASA/TP-2002-211556, extended with
    /// constant `c_p` outside `[t_min, t_max]` so `ds°/dT = c_p(T)/T` everywhere
    /// for `T > 0`.
    pub fn entropy_standard(&self, t: f64) -> f64 {
        if !(t > 0.0) {
            return f64::NAN;
        }
        if t < self.t_min {
            let s_min = self.intervals[0].s_over_r(self.t_min) * self.r_gas;
            s_min + self.cp_min * (t / self.t_min).ln()
        } else if t > self.t_max {
            let s_max = self.intervals.last().unwrap().s_over_r(self.t_max) * self.r_gas;
            s_max + self.cp_max * (t / self.t_max).ln()
        } else {
            self.interval_for(t).s_over_r(t) * self.r_gas
        }
    }

    /// Invert `e(T) = e_target` for temperature `T` [K].
    ///
    /// Exact linear closed-form outside `[t_min, t_max]` (in particular,
    /// `e_target <= 0` returns `e_target / cv_min <= 0`, preserving positivity
    /// failure signals without clamping). Inside `[t_min, t_max]`, uses
    /// safeguarded Newton-Raphson with exact derivative `de/dT = c_v(T) > 0`.
    pub fn temperature_from_internal_energy(&self, e_target: f64) -> f64 {
        if !e_target.is_finite() {
            return f64::NAN;
        }
        if e_target <= self.e_min {
            return e_target / self.cv_min;
        }
        if e_target >= self.e_max {
            return self.t_max + (e_target - self.e_max) / self.cv_max;
        }

        let mut lo = self.t_min;
        let mut hi = self.t_max;
        let mut t = (e_target / self.cv_ref).clamp(lo, hi);

        for _ in 0..32 {
            let f = self.internal_energy(t) - e_target;
            if f.abs() <= 1e-13 * e_target.abs().max(1.0) {
                return t;
            }
            if f < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let df = self.cv(t);
            let t_next = t - f / df;
            let t_clamped = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
            if (t_clamped - t).abs() <= 1e-13 * t_clamped.max(1.0) {
                return t_clamped;
            }
            t = t_clamped;
        }
        0.5 * (lo + hi)
    }

    /// Invert `h(T) = h_target` for temperature `T` [K].
    pub fn temperature_from_enthalpy(&self, h_target: f64) -> f64 {
        if !h_target.is_finite() {
            return f64::NAN;
        }
        if h_target <= self.h_min {
            return h_target / self.cp_min;
        }
        if h_target >= self.h_max {
            return self.t_max + (h_target - self.h_max) / self.cp_max;
        }

        let mut lo = self.t_min;
        let mut hi = self.t_max;
        let mut t = (h_target / self.cp_ref).clamp(lo, hi);

        for _ in 0..32 {
            let f = self.enthalpy(t) - h_target;
            if f.abs() <= 1e-13 * h_target.abs().max(1.0) {
                return t;
            }
            if f < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let df = self.cp(t);
            let t_next = t - f / df;
            let t_clamped = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
            if (t_clamped - t).abs() <= 1e-13 * t_clamped.max(1.0) {
                return t_clamped;
            }
            t = t_clamped;
        }
        0.5 * (lo + hi)
    }

    /// Isentropic temperature `T` [K] at pressure `p` given a reference state
    /// `(t_ref, p_ref)` on the same isentrope:
    /// `s°(T) - s°(T_ref) = R ln(p / p_ref)`.
    pub fn isentropic_temperature(&self, t_ref: f64, p_ref: f64, p: f64) -> f64 {
        if !(t_ref > 0.0 && p_ref > 0.0 && p > 0.0) {
            return f64::NAN;
        }
        let s_target = self.entropy_standard(t_ref) + self.r_gas * (p / p_ref).ln();

        // Initial guess from calorically perfect scaling at local gamma(t_ref).
        let g0 = self.gamma(t_ref);
        let mut t = (t_ref * (p / p_ref).powf((g0 - 1.0) / g0)).max(1e-6);

        // Bracket `[lo, hi]` around the root.
        let mut lo = t;
        let mut hi = t;
        while self.entropy_standard(lo) > s_target && lo > 1e-12 {
            lo *= 0.5;
        }
        while self.entropy_standard(hi) < s_target && hi < 1e9 {
            hi *= 2.0;
        }

        t = t.clamp(lo, hi);
        for _ in 0..64 {
            let f = self.entropy_standard(t) - s_target;
            if f.abs() <= 1e-13 * self.r_gas {
                return t;
            }
            if f < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            // ds°/dT = cp(T) / T
            let df = self.cp(t) / t;
            let t_next = t - f / df;
            let t_clamped = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
            if (t_clamped - t).abs() <= 1e-13 * t_clamped.max(1.0) {
                return t_clamped;
            }
            t = t_clamped;
        }
        0.5 * (lo + hi)
    }

    /// Sound speed `a(T) = sqrt(γ(T) R T)` [m/s] directly from temperature `T`.
    #[inline]
    pub fn sound_speed_at(&self, t: f64) -> f64 {
        if !(t > 0.0) {
            return f64::NAN;
        }
        (self.gamma(t) * self.r_gas * t).sqrt()
    }
}

impl Eos for ThermallyPerfectGas {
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
        let t = self.temperature_from_internal_energy(e);
        let p = u.rho * self.r_gas * t;
        PrimVar::new(u.rho, vel_u, vel_v, vel_w, p, t)
    }

    fn prim_to_cons(&self, p: &PrimVar) -> ConsVar {
        let ke = 0.5 * p.rho * (p.u * p.u + p.v * p.v + p.w * p.w);
        let t = p.p / (p.rho * self.r_gas);
        let rho_e = p.rho * self.internal_energy(t) + ke;
        ConsVar::new(p.rho, p.rho * p.u, p.rho * p.v, p.rho * p.w, rho_e)
    }

    fn pressure(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return f64::NAN;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        let t = self.temperature_from_internal_energy(e);
        u.rho * self.r_gas * t
    }

    fn sound_speed(&self, u: &ConsVar) -> f64 {
        if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
            return f64::NAN;
        }
        let e = (u.rho_e - u.kinetic_energy()) / u.rho;
        let t = self.temperature_from_internal_energy(e);
        if !(t > 0.0) {
            return f64::NAN;
        }
        (self.gamma(t) * self.r_gas * t).sqrt()
    }

    #[inline]
    fn r_gas(&self) -> f64 {
        self.r_gas
    }

    #[inline]
    fn cp(&self, t: f64) -> f64 {
        if !t.is_finite() {
            return f64::NAN;
        }
        if t <= self.t_min {
            self.cp_min
        } else if t >= self.t_max {
            self.cp_max
        } else {
            self.interval_for(t).cp_over_r(t) * self.r_gas
        }
    }

    #[inline]
    fn enthalpy(&self, t: f64) -> f64 {
        if !t.is_finite() {
            return f64::NAN;
        }
        if t <= self.t_min {
            self.cp_min * t
        } else if t >= self.t_max {
            self.h_max + self.cp_max * (t - self.t_max)
        } else {
            self.interval_for(t).h_over_rt(t) * self.r_gas * t + self.h_offset
        }
    }
}

// ─── Exact thermally-perfect normal shock (Rankine-Hugoniot) ─────────────────

/// Exact post-shock and stagnation state for a steady normal shock in a
/// [`ThermallyPerfectGas`], solving the Rankine-Hugoniot conservation laws:
///
/// ```text
/// ρ2 u2           = ρ1 u1
/// p2 + ρ2 u2²     = p1 + ρ1 u1²
/// h(T2) + ½ u2²   = h(T1) + ½ u1²
/// p2              = ρ2 R T2
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NormalShockTp {
    /// Upstream Mach number `M1 = u1 / a1`.
    pub m1: f64,
    /// Downstream Mach number `M2 = u2 / a2`.
    pub m2: f64,
    /// Upstream density `ρ1` [kg/m³].
    pub rho1: f64,
    /// Downstream density `ρ2` [kg/m³].
    pub rho2: f64,
    /// Downstream static pressure `p2` [Pa].
    pub p2: f64,
    /// Downstream static temperature `T2` [K].
    pub t2: f64,
    /// Downstream velocity `u2` [m/s].
    pub u2: f64,
    /// Stagnation (total) temperature `T0` [K] satisfying `h(T0) = h(T1) + ½ u1²`.
    pub t0: f64,
    /// Post-shock stagnation (pitot) pressure `p02` [Pa] from isentropic
    /// deceleration of state 2 to `T0`.
    pub p02: f64,
    /// Density ratio `ρ2 / ρ1`.
    pub rho_ratio: f64,
    /// Pressure ratio `p2 / p1`.
    pub p_ratio: f64,
    /// Temperature ratio `T2 / T1`.
    pub t_ratio: f64,
}

/// Solve the exact Rankine-Hugoniot normal-shock jump for a
/// [`ThermallyPerfectGas`] given upstream static pressure `p1` [Pa], static
/// temperature `t1` [K], and normal velocity `u1` [m/s] (must be supersonic,
/// `u1 > a1`).
///
/// # Panics
/// Panics if `p1 <= 0`, `t1 <= 0`, or `u1 <= a1` (subsonic/sonic).
pub fn normal_shock_thermally_perfect(
    eos: &ThermallyPerfectGas,
    p1: f64,
    t1: f64,
    u1: f64,
) -> NormalShockTp {
    assert!(p1 > 0.0 && t1 > 0.0, "upstream (p1, t1) must be positive");
    let r_gas = eos.r_gas();
    let rho1 = p1 / (r_gas * t1);
    let a1 = eos.sound_speed_at(t1);
    let m1 = u1 / a1;
    assert!(m1 > 1.0, "normal shock requires supersonic upstream M1 > 1, got {m1}");

    let h1 = eos.enthalpy(t1);
    let h0 = h1 + 0.5 * u1 * u1;

    // Residual F(r) = h(T2(r)) + 0.5 u1² r² - h0, where r = ρ1/ρ2 = u2/u1 ∈ (0, 1).
    // F(0+) = -h0 < 0, F(1) = 0, and F'(1) < 0 for M1 > 1, so F(1 - eps) > 0.
    let residual = |r: f64| -> f64 {
        let p2 = p1 + rho1 * u1 * u1 * (1.0 - r);
        let t2 = p2 * r / (rho1 * r_gas);
        eos.enthalpy(t2) + 0.5 * u1 * u1 * r * r - h0
    };

    let mut lo = 1e-9_f64;
    let mut hi = 1.0 - 1e-9_f64;
    // Ensure F(hi) > 0 even for M1 very close to 1.
    while residual(hi) <= 0.0 && hi > 0.5 {
        hi = 1.0 - 10.0 * (1.0 - hi);
    }
    assert!(
        residual(lo) < 0.0 && residual(hi) > 0.0,
        "failed to bracket thermally-perfect normal shock root for M1={m1}"
    );

    // Bisection to machine precision (~52 iterations for 64-bit mantissa).
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let f = residual(mid);
        if f.abs() <= 1e-14 * h0.max(1.0) || (hi - lo) <= 1e-14 * mid {
            lo = mid;
            hi = mid;
            break;
        }
        if f < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let r = 0.5 * (lo + hi);
    let rho2 = rho1 / r;
    let u2 = u1 * r;
    let p2 = p1 + rho1 * u1 * u1 * (1.0 - r);
    let t2 = p2 / (rho2 * r_gas);
    let a2 = eos.sound_speed_at(t2);
    let m2 = u2 / a2;

    let t0 = eos.temperature_from_enthalpy(h0);
    let p02 = p2 * ((eos.entropy_standard(t0) - eos.entropy_standard(t2)) / r_gas).exp();

    NormalShockTp {
        m1,
        m2,
        rho1,
        rho2,
        p2,
        t2,
        u2,
        t0,
        p02,
        rho_ratio: rho2 / rho1,
        p_ratio: p2 / p1,
        t_ratio: t2 / t1,
    }
}

// ─── Exact thermally-perfect 1D Riemann (shock-tube) solver ──────────────────

/// 16-point Gauss-Legendre nodes and weights on `[-1, 1]` (Abramowitz & Stegun,
/// Table 25.4).
const GL16_X: [f64; 16] = [
    -0.9894009349916499,
    -0.9445750230732326,
    -0.8656312023878318,
    -0.7554044083550030,
    -0.6178762444026438,
    -0.4580167776572274,
    -0.2816035507792589,
    -0.0950125098376374,
    0.0950125098376374,
    0.2816035507792589,
    0.4580167776572274,
    0.6178762444026438,
    0.7554044083550030,
    0.8656312023878318,
    0.9445750230732326,
    0.9894009349916499,
];

const GL16_W: [f64; 16] = [
    0.0271524594117541,
    0.0622535239386479,
    0.0951585116824928,
    0.1246289712555339,
    0.1495959888165767,
    0.1691565193950025,
    0.1826034150449236,
    0.1894506104550685,
    0.1894506104550685,
    0.1826034150449236,
    0.1691565193950025,
    0.1495959888165767,
    0.1246289712555339,
    0.0951585116824928,
    0.0622535239386479,
    0.0271524594117541,
];

/// Primitive 1D state `(rho, u, p, t)` returned by [`ExactRiemannTp`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RiemannStateTp {
    pub rho: f64,
    pub u: f64,
    pub p: f64,
    pub t: f64,
}

/// Exact 1D Riemann (shock-tube) solution for a [`ThermallyPerfectGas`].
#[derive(Debug, Clone)]
pub struct ExactRiemannTp {
    eos: ThermallyPerfectGas,
    pub left: RiemannStateTp,
    pub right: RiemannStateTp,
    pub p_star: f64,
    pub u_star: f64,
    pub rho_star_l: f64,
    pub t_star_l: f64,
    pub rho_star_r: f64,
    pub t_star_r: f64,
}

/// Rankine-Hugoniot post-shock temperature `T*` for a shock from `(p_k, t_k, rho_k)`
/// to pressure `p_star > p_k`:
/// `h(T*) - h(T_k) = ½ (p* - p_k) (1/ρ_k + R T* / p*)`.
fn shock_temperature_tp(
    eos: &ThermallyPerfectGas,
    p_k: f64,
    t_k: f64,
    rho_k: f64,
    p_star: f64,
) -> f64 {
    let r_gas = eos.r_gas();
    let h_k = eos.enthalpy(t_k);
    let dp = p_star - p_k;
    let inv_rho_k = 1.0 / rho_k;
    let f = |t: f64| -> f64 {
        eos.enthalpy(t) - h_k - 0.5 * dp * (inv_rho_k + r_gas * t / p_star)
    };
    let df = |t: f64| -> f64 { eos.cp(t) - 0.5 * dp * r_gas / p_star };

    let mut lo = t_k;
    let mut hi = t_k * (p_star / p_k).max(1.5);
    while f(hi) <= 0.0 {
        hi *= 2.0;
    }
    let mut t = 0.5 * (lo + hi);
    for _ in 0..40 {
        let val = f(t);
        if val.abs() <= 1e-13 * (eos.enthalpy(t).abs().max(1.0)) {
            return t;
        }
        if val < 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - val / df(t);
        let next = if next > lo && next < hi { next } else { 0.5 * (lo + hi) };
        if (next - t).abs() <= 1e-13 * next.max(1.0) {
            return next;
        }
        t = next;
    }
    0.5 * (lo + hi)
}

/// Exact isentropic Riemann-invariant integral
/// `I(p_a, p_b) = ∫_{p_a}^{p_b} dp / (ρ(p) a(p))` along the isentrope passing
/// through `(t_ref, p_ref)`, integrated in `q = ln(p)` via 16-point
/// Gauss-Legendre quadrature (2 sub-panels).
fn rarefaction_integral_tp(
    eos: &ThermallyPerfectGas,
    t_ref: f64,
    p_ref: f64,
    p_a: f64,
    p_b: f64,
) -> f64 {
    if (p_b - p_a).abs() <= 1e-15 * p_ref {
        return 0.0;
    }
    let r_gas = eos.r_gas();
    let q_a = p_a.ln();
    let q_b = p_b.ln();
    let n_panels = 2;
    let dq = (q_b - q_a) / (n_panels as f64);
    let mut sum = 0.0;
    for panel in 0..n_panels {
        let qa = q_a + (panel as f64) * dq;
        let qb = qa + dq;
        let mid = 0.5 * (qa + qb);
        let half = 0.5 * (qb - qa);
        for (&xi, &wi) in GL16_X.iter().zip(GL16_W.iter()) {
            let q = mid + half * xi;
            let p = q.exp();
            let t = eos.isentropic_temperature(t_ref, p_ref, p);
            let g = eos.gamma(t);
            // dp / (rho * a) = (R * T / a) dq = sqrt(R * T / gamma) dq
            let integrand = (r_gas * t / g).sqrt();
            sum += wi * integrand * half;
        }
    }
    sum
}

/// Wave curve `f_k(p_star)` and post-wave `(rho_star, t_star)`.
/// Positive for a shock (`p_star > p_k`), negative for a rarefaction (`p_star < p_k`).
fn wave_curve_tp(
    eos: &ThermallyPerfectGas,
    st: &RiemannStateTp,
    p_star: f64,
) -> (f64, f64, f64) {
    let r_gas = eos.r_gas();
    if p_star > st.p {
        let t_s = shock_temperature_tp(eos, st.p, st.t, st.rho, p_star);
        let rho_s = p_star / (r_gas * t_s);
        let f = ((p_star - st.p) * (1.0 / st.rho - 1.0 / rho_s).max(0.0)).sqrt();
        (f, rho_s, t_s)
    } else {
        let t_s = eos.isentropic_temperature(st.t, st.p, p_star);
        let rho_s = p_star / (r_gas * t_s);
        let f = -rarefaction_integral_tp(eos, st.t, st.p, p_star, st.p);
        (f, rho_s, t_s)
    }
}

impl ExactRiemannTp {
    /// Solve the exact 1D Riemann problem for a [`ThermallyPerfectGas`].
    pub fn solve(
        eos: ThermallyPerfectGas,
        left_rho: f64,
        left_u: f64,
        left_p: f64,
        right_rho: f64,
        right_u: f64,
        right_p: f64,
    ) -> Self {
        let r_gas = eos.r_gas();
        let left = RiemannStateTp {
            rho: left_rho,
            u: left_u,
            p: left_p,
            t: left_p / (left_rho * r_gas),
        };
        let right = RiemannStateTp {
            rho: right_rho,
            u: right_u,
            p: right_p,
            t: right_p / (right_rho * r_gas),
        };

        // Solve F(p*) = f_L(p*) + f_R(p*) + (u_R - u_L) = 0.
        // F(p*) is strictly increasing in p*.
        let eval = |p: f64| -> f64 {
            let (fl, _, _) = wave_curve_tp(&eos, &left, p);
            let (fr, _, _) = wave_curve_tp(&eos, &right, p);
            fl + fr + (right.u - left.u)
        };

        let mut lo = left.p.min(right.p) * 0.5;
        let mut hi = left.p.max(right.p) * 1.5;
        while eval(lo) > 0.0 && lo > 1e-12 * left.p.min(right.p) {
            lo *= 0.25;
        }
        while eval(hi) < 0.0 {
            hi *= 2.0;
        }
        assert!(
            eval(lo) <= 0.0 && eval(hi) >= 0.0,
            "failed to bracket thermally-perfect Riemann p_star"
        );

        // Bisection in log-pressure for uniform relative accuracy across decades.
        let mut q_lo = lo.ln();
        let mut q_hi = hi.ln();
        for _ in 0..80 {
            let q_mid = 0.5 * (q_lo + q_hi);
            let p_mid = q_mid.exp();
            let val = eval(p_mid);
            if val.abs() <= 1e-13 * (eos.sound_speed_at(left.t) + eos.sound_speed_at(right.t))
                || (q_hi - q_lo) <= 1e-14
            {
                q_lo = q_mid;
                q_hi = q_mid;
                break;
            }
            if val < 0.0 {
                q_lo = q_mid;
            } else {
                q_hi = q_mid;
            }
        }
        let p_star = (0.5 * (q_lo + q_hi)).exp();
        let (fl, rho_star_l, t_star_l) = wave_curve_tp(&eos, &left, p_star);
        let (fr, rho_star_r, t_star_r) = wave_curve_tp(&eos, &right, p_star);
        let u_star = 0.5 * ((left.u - fl) + (right.u + fr));

        Self {
            eos,
            left,
            right,
            p_star,
            u_star,
            rho_star_l,
            t_star_l,
            rho_star_r,
            t_star_r,
        }
    }

    /// Sample the exact self-similar solution at `xi = (x - x0) / t`.
    pub fn sample(&self, xi: f64) -> RiemannStateTp {
        let r_gas = self.eos.r_gas();
        if xi <= self.u_star {
            // Left of contact discontinuity.
            if self.p_star > self.left.p {
                // Left shock
                let m_l = ((self.p_star - self.left.p)
                    / (1.0 / self.left.rho - 1.0 / self.rho_star_l))
                    .sqrt();
                let s_l = self.left.u - m_l / self.left.rho;
                if xi <= s_l {
                    self.left
                } else {
                    RiemannStateTp {
                        rho: self.rho_star_l,
                        u: self.u_star,
                        p: self.p_star,
                        t: self.t_star_l,
                    }
                }
            } else {
                // Left rarefaction
                let a_l = self.eos.sound_speed_at(self.left.t);
                let a_star_l = self.eos.sound_speed_at(self.t_star_l);
                let xi_hl = self.left.u - a_l;
                let xi_tl = self.u_star - a_star_l;
                if xi <= xi_hl {
                    self.left
                } else if xi >= xi_tl {
                    RiemannStateTp {
                        rho: self.rho_star_l,
                        u: self.u_star,
                        p: self.p_star,
                        t: self.t_star_l,
                    }
                } else {
                    // Inside left rarefaction fan: u(p) - a(p) = xi,
                    // where u(p) = u_L + ∫_p^{p_L} dp'/(ρ a) is decreasing in p.
                    let mut q_lo = self.p_star.ln();
                    let mut q_hi = self.left.p.ln();
                    for _ in 0..70 {
                        let q_mid = 0.5 * (q_lo + q_hi);
                        let p = q_mid.exp();
                        let t = self.eos.isentropic_temperature(self.left.t, self.left.p, p);
                        let a = self.eos.sound_speed_at(t);
                        let u = self.left.u
                            + rarefaction_integral_tp(&self.eos, self.left.t, self.left.p, p, self.left.p);
                        if (u - a) > xi {
                            q_lo = q_mid;
                        } else {
                            q_hi = q_mid;
                        }
                        if (q_hi - q_lo) <= 1e-13 {
                            break;
                        }
                    }
                    let p = (0.5 * (q_lo + q_hi)).exp();
                    let t = self.eos.isentropic_temperature(self.left.t, self.left.p, p);
                    let a = self.eos.sound_speed_at(t);
                    RiemannStateTp {
                        rho: p / (r_gas * t),
                        u: xi + a,
                        p,
                        t,
                    }
                }
            }
        } else {
            // Right of contact discontinuity.
            if self.p_star > self.right.p {
                // Right shock
                let m_r = ((self.p_star - self.right.p)
                    / (1.0 / self.right.rho - 1.0 / self.rho_star_r))
                    .sqrt();
                let s_r = self.right.u + m_r / self.right.rho;
                if xi >= s_r {
                    self.right
                } else {
                    RiemannStateTp {
                        rho: self.rho_star_r,
                        u: self.u_star,
                        p: self.p_star,
                        t: self.t_star_r,
                    }
                }
            } else {
                // Right rarefaction
                let a_r = self.eos.sound_speed_at(self.right.t);
                let a_star_r = self.eos.sound_speed_at(self.t_star_r);
                let xi_hr = self.right.u + a_r;
                let xi_tr = self.u_star + a_star_r;
                if xi >= xi_hr {
                    self.right
                } else if xi <= xi_tr {
                    RiemannStateTp {
                        rho: self.rho_star_r,
                        u: self.u_star,
                        p: self.p_star,
                        t: self.t_star_r,
                    }
                } else {
                    // Inside right rarefaction fan: u(p) + a(p) = xi,
                    // where u(p) = u_R - ∫_p^{p_R} dp'/(ρ a) is increasing in p.
                    let mut q_lo = self.p_star.ln();
                    let mut q_hi = self.right.p.ln();
                    for _ in 0..70 {
                        let q_mid = 0.5 * (q_lo + q_hi);
                        let p = q_mid.exp();
                        let t = self.eos.isentropic_temperature(self.right.t, self.right.p, p);
                        let a = self.eos.sound_speed_at(t);
                        let u = self.right.u
                            - rarefaction_integral_tp(&self.eos, self.right.t, self.right.p, p, self.right.p);
                        if (u + a) < xi {
                            q_lo = q_mid;
                        } else {
                            q_hi = q_mid;
                        }
                        if (q_hi - q_lo) <= 1e-13 {
                            break;
                        }
                    }
                    let p = (0.5 * (q_lo + q_hi)).exp();
                    let t = self.eos.isentropic_temperature(self.right.t, self.right.p, p);
                    let a = self.eos.sound_speed_at(t);
                    RiemannStateTp {
                        rho: p / (r_gas * t),
                        u: xi - a,
                        p,
                        t,
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gasdynamics::{
        normal_shock_m2, normal_shock_p_ratio, normal_shock_rho_ratio, normal_shock_t_ratio,
        pitot_over_pinf,
    };
    use crate::IdealGas;

    #[test]
    fn nasa9_air_tabulated_values_tp_2002_211556() {
        let air = ThermallyPerfectGas::air();
        // NASA/TP-2002-211556, p. 284: Δ_f H°(298.15) = -125.530 J/mol
        let h_298 = air.nasa_molar_enthalpy(298.15);
        assert!(
            (h_298 - (-125.530)).abs() < 0.01,
            "H°(298.15) = {h_298}, expected -125.530 J/mol"
        );
        // Room-temperature properties: cp ≈ 1004.7 J/(kg·K), gamma ≈ 1.400.
        assert!((air.cp(298.15) - 1004.727).abs() < 0.05);
        assert!((air.gamma(298.15) - 1.400).abs() < 5e-4);
        // Vibrational excitation at high T lowers gamma monotonically.
        assert!(air.gamma(1000.0) < 1.34 && air.gamma(1000.0) > 1.33);
        assert!(air.gamma(3000.0) < 1.29 && air.gamma(3000.0) > 1.28);
        assert!(air.gamma(6000.0) < 1.27 && air.gamma(6000.0) > 1.26);
        assert!(air.cp(3000.0) > air.cp(1000.0));
        assert!(air.cp(6000.0) > air.cp(3000.0));
    }

    #[test]
    fn thermodynamic_consistency_derivatives() {
        let air = ThermallyPerfectGas::air();
        let r = air.r_gas();
        for &t in &[210.0, 300.0, 600.0, 990.0, 1010.0, 1500.0, 2500.0, 4000.0, 5800.0] {
            let dt = 1e-4 * t;
            let dh_dt = (air.enthalpy(t + dt) - air.enthalpy(t - dt)) / (2.0 * dt);
            let de_dt = (air.internal_energy(t + dt) - air.internal_energy(t - dt)) / (2.0 * dt);
            let ds_dt = (air.entropy_standard(t + dt) - air.entropy_standard(t - dt)) / (2.0 * dt);
            let cp = air.cp(t);
            let cv = air.cv(t);

            assert!(
                ((dh_dt - cp) / cp).abs() < 1e-8,
                "T={t}: dh/dT={dh_dt} vs cp={cp}"
            );
            assert!(
                ((de_dt - cv) / cv).abs() < 1e-8,
                "T={t}: de/dT={de_dt} vs cv={cv}"
            );
            assert!(
                ((cp - cv - r) / r).abs() < 1e-13,
                "T={t}: Mayer relation cp - cv = {} vs R = {r}",
                cp - cv
            );
            assert!(
                ((ds_dt - cp / t) / (cp / t)).abs() < 1e-8,
                "T={t}: ds°/dT={ds_dt} vs cp/T={}",
                cp / t
            );
        }
    }

    #[test]
    fn knot_continuity_at_1000k_and_bounds() {
        let air = ThermallyPerfectGas::air();
        let eps = 1e-6;
        for &knot in &[200.0, 1000.0, 6000.0] {
            let cp_lo = air.cp(knot - eps);
            let cp_hi = air.cp(knot + eps);
            let h_lo = air.enthalpy(knot - eps);
            let h_hi = air.enthalpy(knot + eps);
            let s_lo = air.entropy_standard(knot - eps);
            let s_hi = air.entropy_standard(knot + eps);
            assert!(
                ((cp_hi - cp_lo) / cp_lo).abs() < 1e-5,
                "cp discontinuity at {knot} K: {cp_lo} vs {cp_hi}"
            );
            assert!(
                ((h_hi - h_lo) / h_lo).abs() < 1e-6,
                "h discontinuity at {knot} K: {h_lo} vs {h_hi}"
            );
            assert!(
                ((s_hi - s_lo) / s_lo).abs() < 1e-6,
                "s° discontinuity at {knot} K: {s_lo} vs {s_hi}"
            );
        }
        // Sensible energy zero at T = 0.
        assert_eq!(air.enthalpy(0.0), 0.0);
        assert_eq!(air.internal_energy(0.0), 0.0);
    }

    #[test]
    fn cons_prim_roundtrip_wide_temperature_range() {
        let air = ThermallyPerfectGas::air();
        let r = air.r_gas();
        for &t in &[50.0, 199.0, 200.0, 300.0, 999.5, 1000.5, 2500.0, 5999.0, 7500.0] {
            let rho = 1.1;
            let p = rho * r * t;
            let prim = PrimVar::new(rho, 1200.0, -300.0, 50.0, p, t);
            let cons = air.prim_to_cons(&prim);
            let prim2 = air.cons_to_prim(&cons);
            assert!((prim2.rho - prim.rho).abs() <= 1e-13 * prim.rho);
            assert!((prim2.u - prim.u).abs() <= 1e-12 * prim.u.abs().max(1.0));
            assert!((prim2.p - prim.p).abs() <= 1e-11 * prim.p, "T={t}: p mismatch");
            assert!((prim2.t - prim.t).abs() <= 1e-11 * prim.t, "T={t}: t mismatch");
            let a = air.sound_speed(&cons);
            let a_ref = (air.gamma(t) * r * t).sqrt();
            assert!((a - a_ref).abs() <= 1e-11 * a_ref, "T={t}: a mismatch");
        }
    }

    #[test]
    fn positivity_negative_energy_and_density() {
        let air = ThermallyPerfectGas::air();
        // Negative internal energy (rho_e < KE) must yield negative pressure, never clamped > 0.
        let neg_e = ConsVar::new(1.0, 100.0, 0.0, 0.0, 1000.0); // KE = 5000 > rho_e
        let p_neg = air.pressure(&neg_e);
        assert!(p_neg < 0.0, "negative internal energy must give p < 0, got {p_neg}");
        assert!(air.sound_speed(&neg_e).is_nan());

        // Zero internal energy gives p == 0 (fails !(p > 0.0)).
        let zero_e = ConsVar::new(1.0, 0.0, 0.0, 0.0, 0.0);
        assert_eq!(air.pressure(&zero_e), 0.0);

        // Non-positive density or NaN yields NaN pressure (fails !(p > 0.0)).
        let neg_rho = ConsVar::new(-1.0, 0.0, 0.0, 0.0, 1e5);
        assert!(air.pressure(&neg_rho).is_nan());
        let nan_u = ConsVar::new(1.0, 0.0, 0.0, 0.0, f64::NAN);
        assert!(air.pressure(&nan_u).is_nan());
    }

    #[test]
    fn calorically_perfect_limit_matches_ideal_gas() {
        let cp_gas = IdealGas::air();
        let tp_const = ThermallyPerfectGas::constant_cp(cp_gas.gamma, cp_gas.r_gas);

        for &t in &[150.0, 300.0, 1500.0, 5000.0] {
            assert!(((tp_const.cp(t) - cp_gas.cp(t)) / cp_gas.cp(t)).abs() < 1e-13);
            assert!(((tp_const.gamma(t) - cp_gas.gamma) / cp_gas.gamma).abs() < 1e-13);
            let p = 1.2 * cp_gas.r_gas * t;
            let prim = PrimVar::new(1.2, 500.0, 0.0, 0.0, p, t);
            let u_cp = cp_gas.prim_to_cons(&prim);
            let u_tp = tp_const.prim_to_cons(&prim);
            assert!(((u_tp.rho_e - u_cp.rho_e) / u_cp.rho_e).abs() < 1e-13);
            assert!(((tp_const.pressure(&u_tp) - cp_gas.pressure(&u_cp)) / p).abs() < 1e-12);
            assert!(
                ((tp_const.sound_speed(&u_tp) - cp_gas.sound_speed(&u_cp))
                    / cp_gas.sound_speed(&u_cp))
                .abs()
                    < 1e-12
            );
        }

        // Exact normal shock must match NACA 1135 closed-form relations to machine precision.
        let p1 = 1000.0;
        let t1 = 300.0;
        let a1 = tp_const.sound_speed_at(t1);
        for &m1 in &[1.5, 3.0, 6.0, 10.0] {
            let sh = normal_shock_thermally_perfect(&tp_const, p1, t1, m1 * a1);
            assert!((sh.p_ratio - normal_shock_p_ratio(m1, 1.4)).abs() < 1e-10 * sh.p_ratio);
            assert!((sh.rho_ratio - normal_shock_rho_ratio(m1, 1.4)).abs() < 1e-10 * sh.rho_ratio);
            assert!((sh.t_ratio - normal_shock_t_ratio(m1, 1.4)).abs() < 1e-10 * sh.t_ratio);
            assert!((sh.m2 - normal_shock_m2(m1, 1.4)).abs() < 1e-10);
            assert!(
                ((sh.p02 / p1) - pitot_over_pinf(m1, 1.4)).abs() < 1e-10 * (sh.p02 / p1),
                "pitot mismatch at M={m1}"
            );
        }
    }

    #[test]
    fn normal_shock_tp_conservation_and_high_mach_trend() {
        let air = ThermallyPerfectGas::air();
        let p1 = 1000.0;
        let t1 = 300.0;
        let a1 = air.sound_speed_at(t1);

        for &m1 in &[2.0, 4.0, 6.0, 8.0] {
            let u1 = m1 * a1;
            let sh = normal_shock_thermally_perfect(&air, p1, t1, u1);
            // Rankine-Hugoniot conservation laws.
            let mass_err = (sh.rho2 * sh.u2 - sh.rho1 * u1).abs() / (sh.rho1 * u1);
            let mom_err = ((sh.p2 + sh.rho2 * sh.u2 * sh.u2) - (p1 + sh.rho1 * u1 * u1)).abs()
                / (p1 + sh.rho1 * u1 * u1);
            let h0_1 = air.enthalpy(t1) + 0.5 * u1 * u1;
            let h0_2 = air.enthalpy(sh.t2) + 0.5 * sh.u2 * sh.u2;
            let eng_err = (h0_2 - h0_1).abs() / h0_1;
            assert!(mass_err < 1e-12, "M={m1}: mass_err={mass_err}");
            assert!(mom_err < 1e-12, "M={m1}: mom_err={mom_err}");
            assert!(eng_err < 1e-12, "M={m1}: eng_err={eng_err}");
            assert!(sh.m2 < 1.0 && sh.m2 > 0.0);
            // Second law: entropy must increase across a compression shock.
            let ds = air.entropy_standard(sh.t2)
                - air.entropy_standard(t1)
                - air.r_gas() * (sh.p2 / p1).ln();
            assert!(ds > 0.0, "M={m1}: entropy must increase, ds={ds}");
        }

        // At M = 6, vibrational excitation in TP air must give strictly lower T2,
        // strictly higher rho2/rho1, and strictly lower T0 than calorically perfect gamma=1.4.
        let m1 = 6.0;
        let sh = normal_shock_thermally_perfect(&air, p1, t1, m1 * a1);
        let t_ratio_cp = normal_shock_t_ratio(m1, 1.4);
        let rho_ratio_cp = normal_shock_rho_ratio(m1, 1.4);
        let t0_cp = t1 * (1.0 + 0.2 * m1 * m1);
        assert!(
            sh.t_ratio < 0.92 * t_ratio_cp,
            "TP T2/T1={} should be significantly below CP {}",
            sh.t_ratio,
            t_ratio_cp
        );
        assert!(
            sh.rho_ratio > 1.08 * rho_ratio_cp,
            "TP rho2/rho1={} should be significantly above CP {}",
            sh.rho_ratio,
            rho_ratio_cp
        );
        assert!(
            sh.t0 < 0.92 * t0_cp,
            "TP T0={} should be significantly below CP {}",
            sh.t0,
            t0_cp
        );
    }

    #[test]
    fn exact_riemann_tp_wave_relations() {
        let air = ThermallyPerfectGas::air();
        let r = air.r_gas();
        // High-temperature shock tube: T_L = 3000 K, p_L = 10 bar; T_R = 300 K, p_R = 1 bar.
        let p_l = 1.0e6;
        let t_l = 3000.0;
        let rho_l = p_l / (r * t_l);
        let p_r = 1.0e5;
        let t_r = 300.0;
        let rho_r = p_r / (r * t_r);

        let sol = ExactRiemannTp::solve(air.clone(), rho_l, 0.0, p_l, rho_r, 0.0, p_r);
        assert!(sol.p_star > p_r && sol.p_star < p_l);
        assert!(sol.u_star > 0.0);

        // Left wave is a rarefaction: entropy must be conserved from L to *L.
        let ds_l = air.entropy_standard(sol.t_star_l)
            - air.entropy_standard(t_l)
            - r * (sol.p_star / p_l).ln();
        assert!(ds_l.abs() < 1e-10 * r, "rarefaction entropy drift: {ds_l}");

        // Right wave is a shock: Rankine-Hugoniot jump across right shock.
        let h_jump = air.enthalpy(sol.t_star_r) - air.enthalpy(t_r);
        let rh_rhs = 0.5 * (sol.p_star - p_r) * (1.0 / rho_r + 1.0 / sol.rho_star_r);
        assert!(
            ((h_jump - rh_rhs) / h_jump.abs()).abs() < 1e-11,
            "shock Hugoniot mismatch: {h_jump} vs {rh_rhs}"
        );

        // Sample inside the rarefaction fan: entropy must also match L.
        let a_l = air.sound_speed_at(t_l);
        let a_sl = air.sound_speed_at(sol.t_star_l);
        let xi_mid = 0.5 * (-a_l + (sol.u_star - a_sl));
        let st_mid = sol.sample(xi_mid);
        let ds_mid = air.entropy_standard(st_mid.t)
            - air.entropy_standard(t_l)
            - r * (st_mid.p / p_l).ln();
        assert!(ds_mid.abs() < 1e-10 * r, "fan entropy drift: {ds_mid}");
    }
}
