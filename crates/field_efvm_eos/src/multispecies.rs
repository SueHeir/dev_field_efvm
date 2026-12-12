//! Thermally-perfect multi-species gas mixture EOS with NASA-7 polynomials and Wilke transport.

use crate::thermally_perfect::R_UNIVERSAL_NASA;
use crate::transport::SutherlandParams;

/// Standard-state reference pressure for NASA-7 polynomials (Pa, 1 bar).
pub const P_REF_NASA7: f64 = 100_000.0;

/// Maximum number of tracked chemical elements per mixture (stack-allocated).
pub const MAX_ELEMENTS: usize = 8;

/// Stack-allocated scratch capacity for allocation-free per-cell mixture evaluations.
const MAX_STACK_SPECIES: usize = 32;

/// Atomic molar mass of nitrogen [kg/mol] (IUPAC / NASA TM-4513).
pub const M_ATOM_N: f64 = 0.014_006_7;
/// Atomic molar mass of oxygen [kg/mol] (IUPAC / NASA TM-4513).
pub const M_ATOM_O: f64 = 0.015_999_4;
/// Atomic molar mass of carbon [kg/mol] (IUPAC / NASA TM-4513).
pub const M_ATOM_C: f64 = 0.012_011;

/// Chemical element descriptor.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementSpec {
    /// Element symbol (e.g., `"N"`, `"O"`, `"C"`).
    pub name: String,
    /// Atomic molar mass [kg/mol].
    pub atomic_mass: f64,
}

impl ElementSpec {
    /// Create an element descriptor with positive finite `atomic_mass` [kg/mol].
    pub fn new(name: impl Into<String>, atomic_mass: f64) -> Self {
        assert!(
            atomic_mass.is_finite() && atomic_mass > 0.0,
            "ElementSpec: atomic_mass must be finite and > 0, got {atomic_mass}"
        );
        Self {
            name: name.into(),
            atomic_mass,
        }
    }
}

/// One temperature interval `[t_min, t_max]` of a NASA-7 polynomial (NASA TM-4513).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nasa7Interval {
    /// Lower temperature bound (K).
    pub t_min: f64,
    /// Upper temperature bound (K).
    pub t_max: f64,
    /// NASA-7 coefficients `[a1, a2, a3, a4, a5, a6, a7]`.
    pub a: [f64; 7],
}

impl Nasa7Interval {
    /// Construct a NASA-7 interval. Panics if bounds are invalid or coefficients non-finite.
    pub fn new(t_min: f64, t_max: f64, a: [f64; 7]) -> Self {
        assert!(
            t_min.is_finite() && t_max.is_finite() && t_min > 0.0 && t_max > t_min,
            "Nasa7Interval: invalid range [{t_min}, {t_max}]"
        );
        assert!(
            a.iter().all(|v| v.is_finite()),
            "Nasa7Interval: non-finite coefficient"
        );
        Self { t_min, t_max, a }
    }

    /// Dimensionless isobaric heat capacity `C_p°(T) / R`.
    #[inline]
    pub fn cp_over_r(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, _, _] = self.a;
        a1 + t * (a2 + t * (a3 + t * (a4 + t * a5)))
    }

    /// Dimensionless standard-state enthalpy `H°(T) / (R T)`.
    #[inline]
    pub fn h_over_rt(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, a6, _] = self.a;
        a1 + t * (0.5 * a2 + t * ((1.0 / 3.0) * a3 + t * (0.25 * a4 + t * (0.2 * a5)))) + a6 / t
    }

    /// Dimensionless standard-state entropy `S°(T) / R`.
    #[inline]
    pub fn s_over_r(&self, t: f64) -> f64 {
        let [a1, a2, a3, a4, a5, _, a7] = self.a;
        a1 * t.ln() + t * (a2 + t * (0.5 * a3 + t * ((1.0 / 3.0) * a4 + t * (0.25 * a5)))) + a7
    }

    /// Dimensionless standard-state Gibbs free energy `G°(T) / (R T) = H°/(RT) - S°/R`.
    #[inline]
    pub fn g_over_rt(&self, t: f64) -> f64 {
        self.h_over_rt(t) - self.s_over_r(t)
    }
}

/// Thermodynamic, elemental, and transport data for one ideal-gas species.
#[derive(Debug, Clone, PartialEq)]
pub struct SpeciesThermo {
    /// Chemical species symbol (e.g., `"N2"`, `"CO2"`).
    pub name: String,
    /// Molar mass `M_s` [kg/mol].
    pub molar_mass: f64,
    /// Inverse molar mass `1 / M_s` [mol/kg].
    pub inv_molar_mass: f64,
    /// Specific gas constant `R_s = R_u / M_s` [J/(kg·K)].
    pub r_specific: f64,
    /// Low-temperature NASA-7 interval `[t_min, t_mid]`.
    pub low: Nasa7Interval,
    /// High-temperature NASA-7 interval `[t_mid, t_max]`.
    pub high: Nasa7Interval,
    /// Sutherland viscosity parameters for pure species `mu_s(T)`.
    pub sutherland: SutherlandParams,
    /// Atom counts per element in the parent mixture's element ordering.
    pub elem_counts: [f64; MAX_ELEMENTS],
}

impl SpeciesThermo {
    /// Construct a species with NASA-7 intervals, Sutherland viscosity, and elemental counts.
    pub fn new(
        name: impl Into<String>,
        molar_mass: f64,
        low: Nasa7Interval,
        high: Nasa7Interval,
        sutherland: SutherlandParams,
        elem_counts: &[f64],
    ) -> Self {
        assert!(
            molar_mass.is_finite() && molar_mass > 0.0,
            "SpeciesThermo: molar_mass must be finite and > 0, got {molar_mass}"
        );
        assert!(
            (low.t_max - high.t_min).abs() <= 1e-6,
            "SpeciesThermo: low.t_max ({}) != high.t_min ({})",
            low.t_max,
            high.t_min
        );
        assert!(
            elem_counts.len() <= MAX_ELEMENTS,
            "SpeciesThermo: at most {MAX_ELEMENTS} elements supported"
        );
        let mut counts = [0.0; MAX_ELEMENTS];
        for (dst, &src) in counts.iter_mut().zip(elem_counts.iter()) {
            assert!(
                src.is_finite() && src >= 0.0,
                "SpeciesThermo: element count must be finite and >= 0, got {src}"
            );
            *dst = src;
        }
        // Remove sub-1e-4 rounding discontinuities in h and s at the NASA-7 midpoint knot
        // so Newton T(e, Y) inversion is smooth to <1e-13 right at t_mid.
        let mut high = high;
        let t_mid = low.t_max;
        let dh = high.h_over_rt(t_mid) - low.h_over_rt(t_mid);
        if dh.abs() < 1e-4 {
            high.a[5] -= t_mid * dh;
        }
        let ds = high.s_over_r(t_mid) - low.s_over_r(t_mid);
        if ds.abs() < 1e-4 {
            high.a[6] -= ds;
        }
        Self {
            name: name.into(),
            molar_mass,
            inv_molar_mass: 1.0 / molar_mass,
            r_specific: R_UNIVERSAL_NASA / molar_mass,
            low,
            high,
            sutherland,
            elem_counts: counts,
        }
    }

    /// Dimensionless heat capacity `C_p°(T) / R` with C¹ constant-`cp` extension outside `[t_min, t_max]`.
    #[inline]
    pub fn cp_over_r(&self, t: f64) -> f64 {
        if t < self.low.t_min {
            self.low.cp_over_r(self.low.t_min)
        } else if t <= self.low.t_max {
            self.low.cp_over_r(t)
        } else if t <= self.high.t_max {
            self.high.cp_over_r(t)
        } else {
            self.high.cp_over_r(self.high.t_max)
        }
    }

    /// Dimensionless enthalpy `H°(T) / (R T)` with C¹ linear extension outside `[t_min, t_max]`.
    #[inline]
    pub fn h_over_rt(&self, t: f64) -> f64 {
        if t < self.low.t_min {
            let t0 = self.low.t_min;
            let cp0 = self.low.cp_over_r(t0);
            let h0_over_r = t0 * self.low.h_over_rt(t0);
            (h0_over_r + cp0 * (t - t0)) / t
        } else if t <= self.low.t_max {
            self.low.h_over_rt(t)
        } else if t <= self.high.t_max {
            self.high.h_over_rt(t)
        } else {
            let t1 = self.high.t_max;
            let cp1 = self.high.cp_over_r(t1);
            let h1_over_r = t1 * self.high.h_over_rt(t1);
            (h1_over_r + cp1 * (t - t1)) / t
        }
    }

    /// Dimensionless standard-state entropy `S°(T) / R` with C¹ extension outside `[t_min, t_max]`.
    #[inline]
    pub fn s_over_r(&self, t: f64) -> f64 {
        if t < self.low.t_min {
            let t0 = self.low.t_min;
            let cp0 = self.low.cp_over_r(t0);
            self.low.s_over_r(t0) + cp0 * (t / t0).ln()
        } else if t <= self.low.t_max {
            self.low.s_over_r(t)
        } else if t <= self.high.t_max {
            self.high.s_over_r(t)
        } else {
            let t1 = self.high.t_max;
            let cp1 = self.high.cp_over_r(t1);
            self.high.s_over_r(t1) + cp1 * (t / t1).ln()
        }
    }

    /// Dimensionless standard-state Gibbs free energy `G°(T) / (R T)`.
    #[inline]
    pub fn g_over_rt(&self, t: f64) -> f64 {
        self.h_over_rt(t) - self.s_over_r(t)
    }

    /// Specific isobaric heat capacity `c_p,s(T)` [J/(kg·K)].
    #[inline]
    pub fn cp(&self, t: f64) -> f64 {
        self.r_specific * self.cp_over_r(t)
    }

    /// Specific isochoric heat capacity `c_v,s(T) = c_p,s(T) - R_s` [J/(kg·K)].
    #[inline]
    pub fn cv(&self, t: f64) -> f64 {
        self.r_specific * (self.cp_over_r(t) - 1.0)
    }

    /// Specific enthalpy `h_s(T)` [J/kg] (includes formation enthalpy).
    #[inline]
    pub fn enthalpy(&self, t: f64) -> f64 {
        self.r_specific * t * self.h_over_rt(t)
    }

    /// Specific internal energy `e_s(T) = h_s(T) - R_s T` [J/kg].
    #[inline]
    pub fn internal_energy(&self, t: f64) -> f64 {
        self.r_specific * t * (self.h_over_rt(t) - 1.0)
    }

    /// Specific standard-state entropy `s°_s(T)` [J/(kg·K)] at `P_REF_NASA7`.
    #[inline]
    pub fn entropy_std(&self, t: f64) -> f64 {
        self.r_specific * self.s_over_r(t)
    }

    /// Pure-species dynamic viscosity `mu_s(T)` [Pa·s].
    #[inline]
    pub fn viscosity(&self, t: f64) -> f64 {
        self.sutherland.mu(t)
    }

    /// Pure-species thermal conductivity `k_s(T)` [W/(m·K)] via modified Eucken relation.
    #[inline]
    pub fn thermal_conductivity(&self, t: f64) -> f64 {
        self.viscosity(t) * (self.cp(t) + 1.25 * self.r_specific)
    }
}

/// Thermally-perfect multi-species ideal-gas mixture EOS with NASA-7 thermo and Wilke transport.
#[derive(Debug, Clone)]
pub struct MultiSpeciesMixtureEos {
    elements: Vec<ElementSpec>,
    species: Vec<SpeciesThermo>,
    t_min_guard: f64,
    wilke_m_quarter: Vec<f64>,
    wilke_inv_denom: Vec<f64>,
}

impl MultiSpeciesMixtureEos {
    /// Construct a multi-species mixture EOS from element and species definitions.
    ///
    /// # Panics
    /// Panics if `species` is empty, `elements.len() > MAX_ELEMENTS`, or any species has
    /// non-positive `cv` at its polynomial bounds.
    pub fn new(elements: Vec<ElementSpec>, species: Vec<SpeciesThermo>) -> Self {
        assert!(!species.is_empty(), "MultiSpeciesMixtureEos: species list must be non-empty");
        assert!(
            elements.len() <= MAX_ELEMENTS,
            "MultiSpeciesMixtureEos: at most {MAX_ELEMENTS} elements supported"
        );
        for sp in &species {
            for &t_chk in &[sp.low.t_min, sp.low.t_max, sp.high.t_max] {
                assert!(
                    sp.cv(t_chk) > 0.0,
                    "MultiSpeciesMixtureEos: non-positive cv for {} at T={t_chk} K",
                    sp.name
                );
            }
        }
        let n = species.len();
        let mut wilke_m_quarter = vec![0.0; n * n];
        let mut wilke_inv_denom = vec![0.0; n * n];
        for i in 0..n {
            let mi = species[i].molar_mass;
            for j in 0..n {
                let mj = species[j].molar_mass;
                wilke_m_quarter[i * n + j] = (mj / mi).powf(0.25);
                wilke_inv_denom[i * n + j] = 1.0 / (8.0 * (1.0 + mi / mj)).sqrt();
            }
        }
        Self {
            elements,
            species,
            t_min_guard: 1.0,
            wilke_m_quarter,
            wilke_inv_denom,
        }
    }

    /// Override the positive temperature guard floor (K, default `1.0 K`).
    pub fn with_t_min_guard(mut self, t_min_guard: f64) -> Self {
        assert!(
            t_min_guard.is_finite() && t_min_guard > 0.0,
            "MultiSpeciesMixtureEos: t_min_guard must be finite and > 0, got {t_min_guard}"
        );
        self.t_min_guard = t_min_guard;
        self
    }

    /// Built-in 5-species air mixture (`N2, O2, NO, N, O`, NASA TM-4513, 200–6000 K).
    pub fn air_5_species() -> Self {
        let elements = vec![
            ElementSpec::new("N", M_ATOM_N),
            ElementSpec::new("O", M_ATOM_O),
        ];
        let species = vec![
            sp_n2(&[2.0, 0.0]),
            sp_o2(&[0.0, 2.0]),
            sp_no(&[1.0, 1.0]),
            sp_n(&[1.0, 0.0]),
            sp_o(&[0.0, 1.0]),
        ];
        Self::new(elements, species)
    }

    /// Built-in 9-species air+carbon mixture (`N2, O2, NO, N, O, CO, CO2, C, C3`, NASA TM-4513, 200–6000 K).
    pub fn air_carbon_9_species() -> Self {
        let elements = vec![
            ElementSpec::new("N", M_ATOM_N),
            ElementSpec::new("O", M_ATOM_O),
            ElementSpec::new("C", M_ATOM_C),
        ];
        let species = vec![
            sp_n2(&[2.0, 0.0, 0.0]),
            sp_o2(&[0.0, 2.0, 0.0]),
            sp_no(&[1.0, 1.0, 0.0]),
            sp_n(&[1.0, 0.0, 0.0]),
            sp_o(&[0.0, 1.0, 0.0]),
            sp_co(&[0.0, 1.0, 1.0]),
            sp_co2(&[0.0, 2.0, 1.0]),
            sp_c(&[0.0, 0.0, 1.0]),
            sp_c3(&[0.0, 0.0, 3.0]),
        ];
        Self::new(elements, species)
    }

    /// Number of species in the mixture.
    #[inline]
    pub fn num_species(&self) -> usize {
        self.species.len()
    }

    /// Number of tracked chemical elements.
    #[inline]
    pub fn num_elements(&self) -> usize {
        self.elements.len()
    }

    /// Slice of species thermodynamic definitions.
    #[inline]
    pub fn species(&self) -> &[SpeciesThermo] {
        &self.species
    }

    /// Slice of element definitions.
    #[inline]
    pub fn elements(&self) -> &[ElementSpec] {
        &self.elements
    }

    /// Positive temperature guard floor (K).
    #[inline]
    pub fn t_min_guard(&self) -> f64 {
        self.t_min_guard
    }

    /// Look up species index by symbol.
    pub fn species_index(&self, name: &str) -> Option<usize> {
        self.species.iter().position(|s| s.name == name)
    }

    /// Guard temperature to be finite and `>= t_min_guard`.
    #[inline]
    pub fn guard_temperature(&self, t: f64) -> f64 {
        if t.is_finite() && t > self.t_min_guard {
            t
        } else {
            self.t_min_guard
        }
    }

    /// Clamp negative/non-finite mass fractions to `0.0` and renormalize to sum to `1.0`.
    pub fn sanitize_mass_fractions(&self, y_in: &[f64], y_out: &mut [f64]) {
        let n = self.species.len();
        debug_assert_eq!(y_in.len(), n);
        debug_assert_eq!(y_out.len(), n);
        let mut sum = 0.0;
        for i in 0..n {
            let yi = y_in[i];
            let v = if yi.is_finite() && yi > 0.0 { yi } else { 0.0 };
            y_out[i] = v;
            sum += v;
        }
        if sum > 0.0 {
            let inv = 1.0 / sum;
            for v in y_out.iter_mut().take(n) {
                *v *= inv;
            }
        } else {
            y_out[0] = 1.0;
        }
    }

    /// Mixture specific gas constant `R_mix(Y) = sum_s Y_s R_s` [J/(kg·K)].
    #[inline]
    pub fn r_mix(&self, y: &[f64]) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let mut r = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            let yc = if yi > 0.0 && yi.is_finite() { yi } else { 0.0 };
            r += yc * sp.r_specific;
            y_sum += yc;
        }
        if y_sum > 0.0 {
            r / y_sum
        } else {
            self.species[0].r_specific
        }
    }

    /// Mixture mean molar mass `M_mix(Y) = R_u / R_mix(Y)` [kg/mol].
    #[inline]
    pub fn molar_mass_mix(&self, y: &[f64]) -> f64 {
        R_UNIVERSAL_NASA / self.r_mix(y)
    }

    /// Convert mass fractions `y` into mole fractions `x_out` without allocation.
    pub fn mole_fractions(&self, y: &[f64], x_out: &mut [f64]) {
        let n = self.species.len();
        debug_assert_eq!(y.len(), n);
        debug_assert_eq!(x_out.len(), n);
        let mut total_moles = 0.0;
        for i in 0..n {
            let yi = y[i];
            let m = if yi > 0.0 && yi.is_finite() {
                yi * self.species[i].inv_molar_mass
            } else {
                0.0
            };
            x_out[i] = m;
            total_moles += m;
        }
        if total_moles > 0.0 {
            let inv = 1.0 / total_moles;
            for v in x_out.iter_mut().take(n) {
                *v *= inv;
            }
        } else {
            x_out[0] = 1.0;
        }
    }

    /// Mixture isobaric specific heat `c_p,mix(Y, T)` [J/(kg·K)].
    #[inline]
    pub fn cp_mix(&self, y: &[f64], t: f64) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let tg = self.guard_temperature(t);
        let mut cp = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                cp += yi * sp.cp(tg);
                y_sum += yi;
            }
        }
        if y_sum > 0.0 {
            cp / y_sum
        } else {
            self.species[0].cp(tg)
        }
    }

    /// Mixture isochoric specific heat `c_v,mix(Y, T)` [J/(kg·K)].
    #[inline]
    pub fn cv_mix(&self, y: &[f64], t: f64) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let tg = self.guard_temperature(t);
        let mut cv = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                cv += yi * sp.cv(tg);
                y_sum += yi;
            }
        }
        if y_sum > 0.0 {
            cv / y_sum
        } else {
            self.species[0].cv(tg)
        }
    }

    /// Mixture ratio of specific heats `gamma(Y, T) = c_p,mix / c_v,mix`.
    #[inline]
    pub fn gamma(&self, y: &[f64], t: f64) -> f64 {
        let tg = self.guard_temperature(t);
        let mut cp = 0.0;
        let mut r = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                cp += yi * sp.cp(tg);
                r += yi * sp.r_specific;
                y_sum += yi;
            }
        }
        if y_sum > 0.0 {
            cp / (cp - r)
        } else {
            let sp0 = &self.species[0];
            let cp0 = sp0.cp(tg);
            cp0 / (cp0 - sp0.r_specific)
        }
    }

    /// Mixture specific enthalpy `h_mix(Y, T)` [J/kg].
    #[inline]
    pub fn enthalpy_mix(&self, y: &[f64], t: f64) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let tg = self.guard_temperature(t);
        let mut h = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                h += yi * sp.enthalpy(tg);
                y_sum += yi;
            }
        }
        if y_sum > 0.0 {
            h / y_sum
        } else {
            self.species[0].enthalpy(tg)
        }
    }

    /// Mixture specific internal energy `e_mix(Y, T) = h_mix(Y, T) - R_mix(Y) T` [J/kg].
    #[inline]
    pub fn internal_energy_mix(&self, y: &[f64], t: f64) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let tg = self.guard_temperature(t);
        let mut e = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                e += yi * sp.internal_energy(tg);
                y_sum += yi;
            }
        }
        if y_sum > 0.0 {
            e / y_sum
        } else {
            self.species[0].internal_energy(tg)
        }
    }

    /// Mixture specific entropy `s_mix(Y, T, p)` [J/(kg·K)] including entropy of mixing.
    pub fn entropy_mix(&self, y: &[f64], t: f64, p: f64) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        let tg = self.guard_temperature(t);
        let pg = if p.is_finite() && p > 0.0 { p } else { P_REF_NASA7 };
        let mut total_moles = 0.0;
        let mut y_sum = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                total_moles += yi * sp.inv_molar_mass;
                y_sum += yi;
            }
        }
        if y_sum <= 0.0 || total_moles <= 0.0 {
            let sp0 = &self.species[0];
            return sp0.entropy_std(tg) - sp0.r_specific * (pg / P_REF_NASA7).ln();
        }
        let inv_moles = 1.0 / total_moles;
        let mut s = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                let xi = yi * sp.inv_molar_mass * inv_moles;
                let term = sp.entropy_std(tg) - sp.r_specific * (xi * pg / P_REF_NASA7).ln();
                s += yi * term;
            }
        }
        s / y_sum
    }

    /// Ideal-gas mixture pressure `p = rho * R_mix(Y) * T` (Pa) with positivity guards.
    #[inline]
    pub fn pressure(&self, rho: f64, y: &[f64], t: f64) -> f64 {
        let rho_g = if rho.is_finite() && rho > 0.0 { rho } else { 0.0 };
        rho_g * self.r_mix(y) * self.guard_temperature(t)
    }

    /// Frozen sound speed `a = sqrt(gamma(Y, T) * R_mix(Y) * T)` [m/s].
    #[inline]
    pub fn sound_speed(&self, y: &[f64], t: f64) -> f64 {
        let tg = self.guard_temperature(t);
        (self.gamma(y, tg) * self.r_mix(y) * tg).sqrt()
    }

    /// Invert `e_mix(Y, T) = e_target` for temperature `T` (K) to `< 1e-12` relative tolerance.
    pub fn temperature_from_internal_energy(&self, e_target: f64, y: &[f64], t_guess: f64) -> f64 {
        self.invert_temperature(e_target, y, t_guess, true)
    }

    /// Invert `h_mix(Y, T) = h_target` for temperature `T` (K) to `< 1e-12` relative tolerance.
    pub fn temperature_from_enthalpy(&self, h_target: f64, y: &[f64], t_guess: f64) -> f64 {
        self.invert_temperature(h_target, y, t_guess, false)
    }

    fn invert_temperature(&self, target: f64, y: &[f64], t_guess: f64, is_internal_energy: bool) -> f64 {
        debug_assert_eq!(y.len(), self.species.len());
        if !target.is_finite() {
            return self.t_min_guard;
        }
        let eval_f_df = |t: f64| -> (f64, f64) {
            let mut val = 0.0;
            let mut deriv = 0.0;
            let mut y_sum = 0.0;
            for (sp, &yi) in self.species.iter().zip(y.iter()) {
                if yi > 0.0 && yi.is_finite() {
                    if is_internal_energy {
                        val += yi * sp.internal_energy(t);
                        deriv += yi * sp.cv(t);
                    } else {
                        val += yi * sp.enthalpy(t);
                        deriv += yi * sp.cp(t);
                    }
                    y_sum += yi;
                }
            }
            if y_sum > 0.0 {
                let inv = 1.0 / y_sum;
                (val * inv, deriv * inv)
            } else {
                let sp0 = &self.species[0];
                if is_internal_energy {
                    (sp0.internal_energy(t), sp0.cv(t))
                } else {
                    (sp0.enthalpy(t), sp0.cp(t))
                }
            }
        };

        let (f_min, _) = eval_f_df(self.t_min_guard);
        if target <= f_min {
            return self.t_min_guard;
        }

        let mut t = self.guard_temperature(t_guess);
        let mut t_lo = self.t_min_guard;
        let mut t_hi = f64::INFINITY;

        for _ in 0..64 {
            let (f, df) = eval_f_df(t);
            let res = f - target;
            if res < 0.0 {
                t_lo = t_lo.max(t);
            } else {
                t_hi = t_hi.min(t);
            }
            let dt = res / df;
            if dt.abs() <= 1e-13 * t.max(1.0) {
                return (t - dt).max(self.t_min_guard);
            }
            let mut t_next = t - dt;
            if !t_next.is_finite() || t_next <= t_lo || t_next >= t_hi {
                if t_hi.is_finite() {
                    t_next = 0.5 * (t_lo + t_hi);
                } else {
                    t_next = (2.0 * t).max(t_lo * 2.0);
                }
            }
            if (t_next - t).abs() <= 1e-13 * t_next.max(1.0) {
                return t_next.max(self.t_min_guard);
            }
            t = t_next;
        }
        t.max(self.t_min_guard)
    }

    /// Wilke (1950) mixture dynamic viscosity `mu_mix(Y, T)` [Pa·s] and thermal conductivity
    /// `k_mix(Y, T)` [W/(m·K)] in a single allocation-free pass.
    pub fn wilke_transport(&self, y: &[f64], t: f64) -> (f64, f64) {
        let n = self.species.len();
        debug_assert_eq!(y.len(), n);
        let tg = self.guard_temperature(t);

        if n <= MAX_STACK_SPECIES {
            let mut x = [0.0; MAX_STACK_SPECIES];
            let mut mu = [0.0; MAX_STACK_SPECIES];
            let mut k = [0.0; MAX_STACK_SPECIES];
            self.mole_fractions(y, &mut x[..n]);
            for i in 0..n {
                let mui = self.species[i].viscosity(tg);
                mu[i] = mui;
                k[i] = mui * (self.species[i].cp(tg) + 1.25 * self.species[i].r_specific);
            }
            let mut mu_mix = 0.0;
            let mut k_mix = 0.0;
            for i in 0..n {
                let xi = x[i];
                if xi <= 0.0 {
                    continue;
                }
                let mut denom = 0.0;
                let row = i * n;
                let mui = mu[i];
                for j in 0..n {
                    let xj = x[j];
                    if xj <= 0.0 {
                        continue;
                    }
                    if i == j {
                        denom += xj;
                    } else {
                        let num = 1.0 + (mui / mu[j]).sqrt() * self.wilke_m_quarter[row + j];
                        let phi_ij = (num * num) * self.wilke_inv_denom[row + j];
                        denom += xj * phi_ij;
                    }
                }
                let weight = xi / denom;
                mu_mix += weight * mui;
                k_mix += weight * k[i];
            }
            return (mu_mix, k_mix);
        }

        // Fallback for n > MAX_STACK_SPECIES: still zero heap allocation.
        let mut total_moles = 0.0;
        for (sp, &yi) in self.species.iter().zip(y.iter()) {
            if yi > 0.0 && yi.is_finite() {
                total_moles += yi * sp.inv_molar_mass;
            }
        }
        if total_moles <= 0.0 {
            let sp0 = &self.species[0];
            return (sp0.viscosity(tg), sp0.thermal_conductivity(tg));
        }
        let inv_moles = 1.0 / total_moles;
        let mut mu_mix = 0.0;
        let mut k_mix = 0.0;
        for i in 0..n {
            let yi = y[i];
            if !(yi > 0.0 && yi.is_finite()) {
                continue;
            }
            let xi = yi * self.species[i].inv_molar_mass * inv_moles;
            let mui = self.species[i].viscosity(tg);
            let ki = mui * (self.species[i].cp(tg) + 1.25 * self.species[i].r_specific);
            let row = i * n;
            let mut denom = 0.0;
            for (j, &yj) in y[..n].iter().enumerate() {
                if !(yj > 0.0 && yj.is_finite()) {
                    continue;
                }
                let xj = yj * self.species[j].inv_molar_mass * inv_moles;
                if i == j {
                    denom += xj;
                } else {
                    let muj = self.species[j].viscosity(tg);
                    let num = 1.0 + (mui / muj).sqrt() * self.wilke_m_quarter[row + j];
                    denom += xj * (num * num) * self.wilke_inv_denom[row + j];
                }
            }
            let weight = xi / denom;
            mu_mix += weight * mui;
            k_mix += weight * ki;
        }
        (mu_mix, k_mix)
    }

    /// Wilke (1950) mixture dynamic viscosity `mu_mix(Y, T)` [Pa·s].
    #[inline]
    pub fn wilke_viscosity(&self, y: &[f64], t: f64) -> f64 {
        self.wilke_transport(y, t).0
    }

    /// Wilke (1950) mixture thermal conductivity `k_mix(Y, T)` [W/(m·K)].
    #[inline]
    pub fn wilke_thermal_conductivity(&self, y: &[f64], t: f64) -> f64 {
        self.wilke_transport(y, t).1
    }

    /// Elemental mass densities `rho_e = M_e * sum_s eta_{e,s} * (rho_s / M_s)` [kg/m³].
    pub fn elemental_densities(&self, rho_s: &[f64], elem_out: &mut [f64]) {
        let ne = self.elements.len();
        debug_assert_eq!(rho_s.len(), self.species.len());
        debug_assert_eq!(elem_out.len(), ne);
        for v in elem_out.iter_mut().take(ne) {
            *v = 0.0;
        }
        for (sp, &rs) in self.species.iter().zip(rho_s.iter()) {
            let c_s = rs * sp.inv_molar_mass;
            for (e, value) in elem_out[..ne].iter_mut().enumerate() {
                *value += sp.elem_counts[e] * c_s;
            }
        }
        for (e, value) in elem_out[..ne].iter_mut().enumerate() {
            *value *= self.elements[e].atomic_mass;
        }
    }

    /// Elemental mass fractions `Y_e` computed from species mass fractions `y`.
    pub fn elemental_mass_fractions(&self, y: &[f64], elem_out: &mut [f64]) {
        self.elemental_densities(y, elem_out);
    }
}

// NASA TM-4513 (McBride, Gordon & Reno, 1993) 7-coefficient species data (200-1000-6000 K)
// paired with Sutherland viscosity parameters (White 2006 / Svehla NASA TR R-132).

fn sp_n2(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "N2",
        2.0 * M_ATOM_N,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                3.53100528,
                -1.23660987e-04,
                -5.02999437e-07,
                2.43530612e-09,
                -1.40881235e-12,
                -1046.97628,
                2.96747468,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                2.95257626,
                1.39690057e-03,
                -4.92631691e-07,
                7.86010367e-11,
                -4.60755321e-15,
                -923.948645,
                5.87189252,
            ],
        ),
        SutherlandParams::new(1.663e-5, 273.15, 107.0),
        elems,
    )
}

fn sp_o2(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "O2",
        2.0 * M_ATOM_O,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                3.78245636,
                -2.99673415e-03,
                9.84730200e-06,
                -9.68129508e-09,
                3.24372836e-12,
                -1063.94356,
                3.65767573,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                3.66096083,
                6.56365523e-04,
                -1.41149485e-07,
                2.05797658e-11,
                -1.29913248e-15,
                -1215.97725,
                3.41536184,
            ],
        ),
        SutherlandParams::new(1.919e-5, 273.15, 139.0),
        elems,
    )
}

fn sp_no(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "NO",
        M_ATOM_N + M_ATOM_O,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                4.21859896,
                -4.63988124e-03,
                1.10443049e-05,
                -9.34055507e-09,
                2.80554874e-12,
                9845.09964,
                2.28061001,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                3.26071234,
                1.19101135e-03,
                -4.29122646e-07,
                6.94481463e-11,
                -4.03295681e-15,
                9921.43132,
                6.36900518,
            ],
        ),
        SutherlandParams::new(1.780e-5, 273.15, 128.0),
        elems,
    )
}

fn sp_n(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "N",
        M_ATOM_N,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [2.5, 0.0, 0.0, 0.0, 0.0, 5.61046378e+04, 4.19390932],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                2.41594293,
                1.74890600e-04,
                -1.19023667e-07,
                3.02262387e-11,
                -2.03609790e-15,
                5.61337748e+04,
                4.64960986,
            ],
        ),
        SutherlandParams::new(1.750e-5, 273.15, 110.0),
        elems,
    )
}

fn sp_o(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "O",
        M_ATOM_O,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                3.16826710,
                -3.27931884e-03,
                6.64306396e-06,
                -6.12806624e-09,
                2.11265971e-12,
                2.91222592e+04,
                2.05193346,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                2.54363697,
                -2.73162486e-05,
                -4.19029520e-09,
                4.95481845e-12,
                -4.79553694e-16,
                2.92260120e+04,
                4.92229457,
            ],
        ),
        SutherlandParams::new(1.950e-5, 273.15, 120.0),
        elems,
    )
}

fn sp_co(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "CO",
        M_ATOM_C + M_ATOM_O,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                3.57953347,
                -6.10353680e-04,
                1.01681433e-06,
                9.07005884e-10,
                -9.04424499e-13,
                -1.43440860e+04,
                3.50840928,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                3.04848583,
                1.35172818e-03,
                -4.85794075e-07,
                7.88536486e-11,
                -4.69807489e-15,
                -1.42661171e+04,
                6.01709790,
            ],
        ),
        SutherlandParams::new(1.657e-5, 273.15, 136.0),
        elems,
    )
}

fn sp_co2(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "CO2",
        M_ATOM_C + 2.0 * M_ATOM_O,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                2.35677352,
                8.98459677e-03,
                -7.12356269e-06,
                2.45919022e-09,
                -1.43699548e-13,
                -4.83719697e+04,
                9.90105222,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                4.63659493,
                2.74131991e-03,
                -9.95828531e-07,
                1.60373011e-10,
                -9.16103468e-15,
                -4.90249341e+04,
                -1.93534855,
            ],
        ),
        SutherlandParams::new(1.370e-5, 273.15, 222.0),
        elems,
    )
}

fn sp_c(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "C",
        M_ATOM_C,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                2.55423955,
                -3.21537724e-04,
                7.33792245e-07,
                -7.32234889e-10,
                2.66521446e-13,
                8.54438832e+04,
                4.53130848,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                2.60558298,
                -1.95934335e-04,
                1.06737219e-07,
                -1.64239390e-11,
                8.18705752e-16,
                8.54129443e+04,
                4.19238681,
            ],
        ),
        SutherlandParams::new(1.500e-5, 273.15, 120.0),
        elems,
    )
}

fn sp_c3(elems: &[f64]) -> SpeciesThermo {
    SpeciesThermo::new(
        "C3",
        3.0 * M_ATOM_C,
        Nasa7Interval::new(
            200.0,
            1000.0,
            [
                5.43283963,
                -4.46754383e-03,
                1.49321482e-05,
                -1.47953138e-08,
                5.01421112e-12,
                9.94957222e+04,
                -1.58720715,
            ],
        ),
        Nasa7Interval::new(
            1000.0,
            6000.0,
            [
                4.80357768,
                2.14511233e-03,
                -1.07292074e-06,
                2.60735259e-10,
                -2.01631960e-14,
                9.93965416e+04,
                0.389369308,
            ],
        ),
        SutherlandParams::new(1.250e-5, 273.15, 200.0),
        elems,
    )
}
