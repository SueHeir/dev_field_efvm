//! The excess-shear erosion law, in the two forms the literature actually uses.
//!
//! # Roberts' shear balance (1964), as modified by Metzger, Lane & Immer (2008)
//!
//! Roberts assumed that the erosion rate is set by the **excess shear stress** in
//! the gas — the amount above what is needed to make grains roll — and that the
//! portion of the shear consumed in accelerating the liberated grains to their
//! final speed closes the balance. Metzger, Lane & Immer 2008 (*Modification of
//! Roberts' theory for rocket exhaust plumes eroding lunar soil*, Earth & Space
//! 2008, NTRS 20130012034) write that balance as their Eq. (1):
//!
//! ```text
//!     ½ α u (dm/dt) = τ − τ₀
//! ```
//!
//! with `τ` the shear stress in the gas, `τ₀` the shear strength of the soil, `u`
//! the gas velocity, `m` the mass eroded per unit area, and `α` the dimensionless
//! fraction of the gas velocity the particle attains (`αu` is the particle speed).
//! Rearranged, that is the erosion-rate law this module evaluates:
//!
//! ```text
//!     ṁ = 2 (τ − τ₀) / (α u)        for τ > τ₀,   0 otherwise
//! ```
//!
//! Units check: `(m/s)·(kg m⁻² s⁻¹) = kg m⁻¹ s⁻² = Pa`.
//!
//! **What is deliberately not here.** Roberts' closure for `α` itself (Metzger
//! 2008 Eqs. 2–4, a function of particle diameter, chamber viscosity and
//! temperature, thrust, lander height, particle density, drag coefficient and the
//! engine's hypersonic parameter `k_hyper = γ(γ−1)M²`) is **not** implemented:
//! the only copy of that paper available here is a scanned OCR in which Eqs. 2
//! and 3 are not legible, and inventing a closure from a garbled transcription
//! would put an unsourced number into the physics. `α` is therefore a required
//! caller input, which is also how a calibration would treat it. Likewise their
//! integration over the JSC-1A particle-size distribution `P(D)` (Eq. 5) and the
//! Sheldon–Kanhere divot model (Eq. 8) are out of scope for a surface-load
//! post-processor; see the FOLLOWUPs in the benchmark README.
//!
//! # DIGGEM's power law (Shurtz et al. 2023)
//!
//! MSFC's Descent Interpolated Gas Granular Erosion Model, as described in
//! Shurtz, Krolick, Weaver, Liever & West, *Progress in Plume Induced Erosion and
//! Cratering Simulations with Loci/CHEM-DIGGEM* (NTRS 20230015629), writes the
//! same physics as a calibrated power law, their Eq. (1):
//!
//! ```text
//!     ṁ(x, y, t) = C (τ(x, y, t) − τ_threshold)^n
//! ```
//!
//! and states that "`C`, `n`, and `τ_threshold` are model parameters which must be
//! calibrated using available data", their own values having come from matching
//! CFD shear for the Apollo 12 LM against Lane & Metzger's optical-extinction
//! erosion rates. **That paper publishes no numeric values for `C`, `n` or
//! `τ_threshold`**, so none are provided here — they are caller inputs, and a
//! default would be a fabricated calibration.
//!
//! Their Eq. (2) converts the same flux to a surface displacement,
//! `d = −[C(τ−τ₀)^n/ρ] dt`, which is [`crate::CraterDepth`].
//!
//! # The two forms are one law
//!
//! Roberts' balance *is* the DIGGEM power law with `n = 1` and
//! `C = 2/(αu)` — a velocity-dependent coefficient rather than a constant. That
//! identity is asserted as a test ([`ErosionLaw::equivalent_power_law_c`]), and it
//! is the practical reason to carry both: DIGGEM's constant `C` absorbs the gas
//! velocity into a calibration, Roberts' form keeps it explicit and so responds
//! to a CFD solution that resolves the near-wall gas speed.

/// An excess-shear erosion law: shear stress (and gas speed) → eroded mass flux.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ErosionLaw {
    /// Roberts' shear balance, `ṁ = 2(τ − τ₀)/(α u)` — Metzger, Lane & Immer
    /// 2008 Eq. (1). `alpha` is the fraction of the gas velocity the grain
    /// attains, `0 < α ≤ 1`.
    RobertsShearBalance {
        /// `α`, the grain/gas velocity ratio [-].
        alpha: f64,
        /// `τ₀`, the shear strength of the soil [Pa].
        tau_threshold: f64,
    },
    /// DIGGEM's calibrated power law, `ṁ = C (τ − τ₀)^n` — Shurtz et al. 2023
    /// Eq. (1). `c` carries whatever units make `ṁ` kg m⁻² s⁻¹ for the chosen
    /// `n`.
    DiggemPowerLaw {
        /// `C`, the calibrated coefficient.
        c: f64,
        /// `n`, the calibrated exponent [-].
        n: f64,
        /// `τ₀`, the threshold shear stress [Pa].
        tau_threshold: f64,
    },
}

impl ErosionLaw {
    /// `τ₀` [Pa] — below this, nothing erodes.
    #[inline]
    pub fn tau_threshold(&self) -> f64 {
        match *self {
            ErosionLaw::RobertsShearBalance { tau_threshold, .. } => tau_threshold,
            ErosionLaw::DiggemPowerLaw { tau_threshold, .. } => tau_threshold,
        }
    }

    /// Eroded mass flux `ṁ` [kg m⁻² s⁻¹] at wall shear `tau` [Pa] and gas speed
    /// `gas_speed` [m/s].
    ///
    /// **One-sided by construction:** `τ ≤ τ₀` gives exactly `0.0`, never a
    /// negative flux and never `NaN` from a fractional power of a negative
    /// number. A non-positive `α u` also gives `0.0` — a stationary gas erodes
    /// nothing, and that is the finite limit of the balance, not a division by
    /// zero.
    #[inline]
    pub fn mass_flux(&self, tau: f64, gas_speed: f64) -> f64 {
        let excess = tau - self.tau_threshold();
        if !(excess > 0.0) || !tau.is_finite() {
            return 0.0;
        }
        match *self {
            ErosionLaw::RobertsShearBalance { alpha, .. } => {
                let au = alpha * gas_speed;
                if !(au > 0.0) || !au.is_finite() {
                    0.0
                } else {
                    2.0 * excess / au
                }
            }
            ErosionLaw::DiggemPowerLaw { c, n, .. } => {
                let f = c * excess.powf(n);
                if f.is_finite() {
                    f
                } else {
                    0.0
                }
            }
        }
    }

    /// The DIGGEM coefficient `C` this law is equivalent to at gas speed
    /// `gas_speed`, with `n = 1`.
    ///
    /// For Roberts that is `2/(αu)`; for a power law it is `c` itself (and only
    /// meaningful when `n == 1`). This is the bridge between the two
    /// parameterisations, and the thing a calibration against DIGGEM's published
    /// `C` would compare against.
    pub fn equivalent_power_law_c(&self, gas_speed: f64) -> f64 {
        match *self {
            ErosionLaw::RobertsShearBalance { alpha, .. } => {
                let au = alpha * gas_speed;
                if au > 0.0 {
                    2.0 / au
                } else {
                    0.0
                }
            }
            ErosionLaw::DiggemPowerLaw { c, .. } => c,
        }
    }

    /// Scale the law's rate coefficient by `factor`, leaving the threshold alone.
    ///
    /// This is DIGGEM's **time-compression** device, stated explicitly rather
    /// than hidden: Shurtz et al. 2023 compress the landing timescale by a factor
    /// of 100 and implement it by "multiplying the constant C in the erosion/
    /// shear stress calculation by 100" (and the vehicle-motion times likewise).
    /// It changes the answer *on purpose* — the eroded mass per unit of simulated
    /// time is 100× the physical rate — so it must never be applied silently. For
    /// Roberts the equivalent move is dividing `α` by the factor, which is what
    /// this does.
    pub fn with_rate_factor(self, factor: f64) -> Self {
        match self {
            ErosionLaw::RobertsShearBalance { alpha, tau_threshold } => {
                ErosionLaw::RobertsShearBalance { alpha: alpha / factor, tau_threshold }
            }
            ErosionLaw::DiggemPowerLaw { c, n, tau_threshold } => {
                ErosionLaw::DiggemPowerLaw { c: c * factor, n, tau_threshold }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roberts_matches_its_source_equation() {
        // Metzger 2008 Eq. 1: ½ α u ṁ = τ − τ₀. Check the balance closes.
        let (alpha, u, tau, tau0) = (0.25, 400.0, 12.0, 2.0);
        let law = ErosionLaw::RobertsShearBalance { alpha, tau_threshold: tau0 };
        let mdot = law.mass_flux(tau, u);
        let lhs = 0.5 * alpha * u * mdot;
        assert!((lhs - (tau - tau0)).abs() < 1e-12, "balance does not close: {lhs}");
    }

    #[test]
    fn roberts_is_the_power_law_with_n_one_and_c_two_over_alpha_u() {
        let (alpha, u, tau0) = (0.3, 250.0, 1.5);
        let roberts = ErosionLaw::RobertsShearBalance { alpha, tau_threshold: tau0 };
        let c = roberts.equivalent_power_law_c(u);
        assert!((c - 2.0 / (alpha * u)).abs() < 1e-15);
        let diggem = ErosionLaw::DiggemPowerLaw { c, n: 1.0, tau_threshold: tau0 };
        for tau in [0.0, 1.0, 1.5, 1.5000001, 3.0, 20.0, 1e4] {
            let a = roberts.mass_flux(tau, u);
            let b = diggem.mass_flux(tau, u);
            assert!((a - b).abs() <= 1e-13 * a.abs().max(1.0), "tau={tau}: {a} vs {b}");
        }
    }

    #[test]
    fn below_threshold_is_exactly_zero_both_forms() {
        let r = ErosionLaw::RobertsShearBalance { alpha: 0.2, tau_threshold: 5.0 };
        let d = ErosionLaw::DiggemPowerLaw { c: 1e-3, n: 1.7, tau_threshold: 5.0 };
        for tau in [-1.0, 0.0, 4.9999, 5.0] {
            assert_eq!(r.mass_flux(tau, 300.0), 0.0, "roberts at tau={tau}");
            assert_eq!(d.mass_flux(tau, 300.0), 0.0, "diggem at tau={tau}");
        }
        // And a fractional exponent below threshold must not produce NaN.
        assert!(d.mass_flux(4.0, 300.0).is_finite());
    }

    #[test]
    fn zero_gas_speed_erodes_nothing_instead_of_dividing_by_zero() {
        let r = ErosionLaw::RobertsShearBalance { alpha: 0.2, tau_threshold: 0.0 };
        assert_eq!(r.mass_flux(10.0, 0.0), 0.0);
        assert_eq!(r.mass_flux(10.0, -3.0), 0.0);
        assert!(r.mass_flux(10.0, f64::NAN).is_finite());
    }

    #[test]
    fn rate_factor_scales_flux_but_not_threshold() {
        let d = ErosionLaw::DiggemPowerLaw { c: 2.0, n: 1.3, tau_threshold: 4.0 };
        let f = d.with_rate_factor(100.0);
        assert_eq!(f.tau_threshold(), 4.0);
        assert!((f.mass_flux(9.0, 1.0) - 100.0 * d.mass_flux(9.0, 1.0)).abs() < 1e-9);
        let r = ErosionLaw::RobertsShearBalance { alpha: 0.4, tau_threshold: 4.0 };
        let rf = r.with_rate_factor(100.0);
        assert!((rf.mass_flux(9.0, 500.0) - 100.0 * r.mass_flux(9.0, 500.0)).abs() < 1e-9);
    }

    #[test]
    fn power_law_exponent_is_honoured() {
        let d = ErosionLaw::DiggemPowerLaw { c: 3.0, n: 2.0, tau_threshold: 1.0 };
        assert!((d.mass_flux(4.0, 0.0) - 3.0 * 9.0).abs() < 1e-12);
    }
}
