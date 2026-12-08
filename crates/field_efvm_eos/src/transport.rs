//! Variable-property transport models (Sutherland viscosity and Prandtl-number
//! thermal conductivity) with allocation-free Structure-of-Arrays (SoA)
//! evaluation and zero dynamic dispatch.
//!
//! Designed for both CPU hot loops (`field_efvm_solver::viscous_system`) and future
//! GPU / CubeCL kernels: all model types are plain `Copy` value types with
//! static enum dispatch, and [`TransportModel::eval_soa`] writes `mu(T)` and
//! `k(T) = mu(T) * cp / Pr` into caller-owned flat slices with zero heap
//! allocation.

use crate::{Prandtl, Viscosity};

/// Parameters for Sutherland's dynamic-viscosity law:
///
/// ```text
///   mu(T) = mu_ref * (T / T_ref)^(3/2) * (T_ref + S) / (T + S)
/// ```
///
/// Temperatures below [`Self::t_floor`] are clamped to `t_floor` so that
/// non-physical transients or uninitialized ghost cells never produce `NaN` or
/// negative viscosity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SutherlandParams {
    /// Reference dynamic viscosity `mu_ref` [Pa·s] at `t_ref`.
    pub mu_ref: f64,
    /// Reference temperature `T_ref` [K].
    pub t_ref: f64,
    /// Sutherland temperature constant `S` [K].
    pub s: f64,
    /// Positive temperature floor [K] applied before evaluating `T^(3/2)`.
    pub t_floor: f64,
}

impl SutherlandParams {
    /// Air constants matching [`crate::sutherland_viscosity`] bit-for-bit for
    /// all `T >= 1.0 K`:
    /// `mu_ref = 1.827e-5 Pa·s`, `T_ref = 291.15 K`, `S = 120.0 K`.
    pub const AIR: Self = Self {
        mu_ref: 1.827e-5,
        t_ref: 291.15,
        s: 120.0,
        t_floor: 1.0,
    };

    /// Standard air constants from Frank M. White, *Viscous Fluid Flow*, 3rd ed.
    /// (McGraw-Hill, 2006), Table 1-2 / NASA standard air:
    /// `mu_ref = 1.716e-5 Pa·s`, `T_ref = 273.15 K`, `S = 110.4 K`.
    pub const AIR_WHITE: Self = Self {
        mu_ref: 1.716e-5,
        t_ref: 273.15,
        s: 110.4,
        t_floor: 1.0,
    };

    /// Construct custom Sutherland parameters with the default 1 K temperature
    /// floor.
    ///
    /// # Panics
    /// Panics if `mu_ref <= 0`, `t_ref <= 0`, or `s < 0` (or non-finite).
    pub fn new(mu_ref: f64, t_ref: f64, s: f64) -> Self {
        assert!(
            mu_ref.is_finite() && mu_ref > 0.0,
            "SutherlandParams: mu_ref must be finite and > 0, got {mu_ref}"
        );
        assert!(
            t_ref.is_finite() && t_ref > 0.0,
            "SutherlandParams: t_ref must be finite and > 0, got {t_ref}"
        );
        assert!(
            s.is_finite() && s >= 0.0,
            "SutherlandParams: s must be finite and >= 0, got {s}"
        );
        Self {
            mu_ref,
            t_ref,
            s,
            t_floor: 1.0,
        }
    }

    /// Override the temperature floor [K].
    ///
    /// # Panics
    /// Panics if `t_floor <= 0` or non-finite.
    pub fn with_t_floor(mut self, t_floor: f64) -> Self {
        assert!(
            t_floor.is_finite() && t_floor > 0.0,
            "SutherlandParams: t_floor must be finite and > 0, got {t_floor}"
        );
        self.t_floor = t_floor;
        self
    }

    /// Evaluate dynamic viscosity `mu(T)` [Pa·s] at temperature `t` [K].
    #[inline]
    pub fn mu(&self, t: f64) -> f64 {
        let t_eff = if t > self.t_floor { t } else { self.t_floor };
        self.mu_ref * (t_eff / self.t_ref).powf(1.5) * (self.t_ref + self.s) / (t_eff + self.s)
    }

    /// Exact temperature derivative `d(mu)/dT` [Pa·s/K] at temperature `t` [K].
    ///
    /// Returns `0.0` when `t <= self.t_floor` (on the clamped branch).
    #[inline]
    pub fn dmu_dt(&self, t: f64) -> f64 {
        if t.is_nan() || t <= self.t_floor {
            return 0.0;
        }
        let mu = self.mu(t);
        mu * (1.5 / t - 1.0 / (t + self.s))
    }
}

impl Default for SutherlandParams {
    fn default() -> Self {
        Self::AIR
    }
}

/// Dynamic-viscosity law with static enum dispatch (no `dyn` trait objects).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ViscosityLaw {
    /// Fixed dynamic viscosity `mu` [Pa·s], independent of temperature.
    Constant(f64),
    /// Variable Sutherland viscosity `mu(T)` with explicit parameters.
    Sutherland(SutherlandParams),
}

impl ViscosityLaw {
    /// Dynamic viscosity `mu(T)` [Pa·s].
    #[inline]
    pub fn mu(&self, t: f64) -> f64 {
        match self {
            ViscosityLaw::Constant(mu) => *mu,
            ViscosityLaw::Sutherland(params) => params.mu(t),
        }
    }

    /// Exact temperature derivative `d(mu)/dT` [Pa·s/K].
    #[inline]
    pub fn dmu_dt(&self, t: f64) -> f64 {
        match self {
            ViscosityLaw::Constant(_) => 0.0,
            ViscosityLaw::Sutherland(params) => params.dmu_dt(t),
        }
    }
}

impl From<Viscosity> for ViscosityLaw {
    #[inline]
    fn from(v: Viscosity) -> Self {
        match v {
            Viscosity::Constant(mu) => ViscosityLaw::Constant(mu),
            Viscosity::Sutherland => ViscosityLaw::Sutherland(SutherlandParams::AIR),
        }
    }
}

/// Complete laminar viscous and thermal transport model:
/// dynamic viscosity `mu(T)` and thermal conductivity `k(T) = mu(T) * cp / Pr`.
///
/// Register as a GRASS resource (`Res<TransportModel>`) to use custom
/// Sutherland parameters or explicit transport coupling; when absent,
/// `field_efvm_solver` constructs it from the existing `Res<Viscosity>` and
/// `Res<Prandtl>` resources, preserving all pre-existing defaults.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransportModel {
    /// Dynamic viscosity law `mu(T)`.
    pub viscosity: ViscosityLaw,
    /// Constant laminar Prandtl number `Pr = mu * cp / k`.
    pub prandtl: Prandtl,
}

impl TransportModel {
    /// Constant-property transport: fixed `mu` and `k = mu * cp / Pr`.
    #[inline]
    pub fn constant(mu: f64, prandtl: Prandtl) -> Self {
        Self {
            viscosity: ViscosityLaw::Constant(mu),
            prandtl,
        }
    }

    /// Variable-property Sutherland transport with explicit parameters and `Pr`.
    #[inline]
    pub fn sutherland(params: SutherlandParams, prandtl: Prandtl) -> Self {
        Self {
            viscosity: ViscosityLaw::Sutherland(params),
            prandtl,
        }
    }

    /// Air Sutherland transport matching [`SutherlandParams::AIR`] and
    /// [`Prandtl::AIR`] (`Pr = 0.72`).
    #[inline]
    pub fn sutherland_air() -> Self {
        Self::sutherland(SutherlandParams::AIR, Prandtl::AIR)
    }

    /// Air Sutherland transport with White Table 1-2 constants
    /// ([`SutherlandParams::AIR_WHITE`]) and `Pr = 0.71`.
    #[inline]
    pub fn sutherland_air_white() -> Self {
        Self::sutherland(SutherlandParams::AIR_WHITE, Prandtl(0.71))
    }

    /// Build from the legacy `(Viscosity, Prandtl)` resource pair.
    #[inline]
    pub fn from_resources(visc: Viscosity, prandtl: Prandtl) -> Self {
        Self {
            viscosity: ViscosityLaw::from(visc),
            prandtl,
        }
    }

    /// Dynamic viscosity `mu(T)` [Pa·s].
    #[inline]
    pub fn mu(&self, t: f64) -> f64 {
        self.viscosity.mu(t)
    }

    /// Dynamic viscosity and its exact temperature derivative `(mu(T), dmu/dT)`.
    #[inline]
    pub fn mu_and_dmu_dt(&self, t: f64) -> (f64, f64) {
        (self.viscosity.mu(t), self.viscosity.dmu_dt(t))
    }

    /// Thermal conductivity `k(T) = mu(T) * cp / Pr` [W/(m·K)].
    #[inline]
    pub fn kappa(&self, t: f64, cp: f64) -> f64 {
        self.viscosity.mu(t) * cp / self.prandtl.0
    }

    /// Thermal conductivity and its exact temperature derivative `(k(T), dk/dT)`
    /// for constant `cp`.
    #[inline]
    pub fn kappa_and_dkappa_dt(&self, t: f64, cp: f64) -> (f64, f64) {
        let (mu, dmu) = self.mu_and_dmu_dt(t);
        (mu * cp / self.prandtl.0, dmu * cp / self.prandtl.0)
    }

    /// Evaluate `(mu(T), k(T))` at a single temperature `t` [K].
    #[inline]
    pub fn eval(&self, t: f64, cp: f64) -> (f64, f64) {
        let mu = self.viscosity.mu(t);
        (mu, mu * cp / self.prandtl.0)
    }

    /// Allocation-free Structure-of-Arrays (SoA) batch evaluation of
    /// `mu(T)` and `k(T) = mu(T) * cp / Pr` over a temperature column.
    ///
    /// The transport variant is dispatched once outside the cell loop (no
    /// per-cell dynamic dispatch, no heap allocation), making the inner kernel
    /// directly vectorizable on CPU and portable to future GPU backends.
    ///
    /// # Panics
    /// Panics if `mu_out.len() != t.len()` or `kappa_out.len() != t.len()`.
    pub fn eval_soa(&self, t: &[f64], cp: f64, mu_out: &mut [f64], kappa_out: &mut [f64]) {
        assert_eq!(mu_out.len(), t.len(), "eval_soa: mu_out length must match t");
        assert_eq!(kappa_out.len(), t.len(), "eval_soa: kappa_out length must match t");
        let pr = self.prandtl.0;
        match self.viscosity {
            ViscosityLaw::Constant(mu_c) => {
                let k_c = mu_c * cp / pr;
                mu_out.fill(mu_c);
                kappa_out.fill(k_c);
            }
            ViscosityLaw::Sutherland(params) => {
                for ((&ti, mo), ko) in t.iter().zip(mu_out.iter_mut()).zip(kappa_out.iter_mut()) {
                    let mu = params.mu(ti);
                    *mo = mu;
                    *ko = mu * cp / pr;
                }
            }
        }
    }
    /// Allocation-free SoA batch evaluation with per-cell `cp(T)` (for
    /// thermally perfect gases where `cp` varies with temperature).
    ///
    /// # Panics
    /// Panics if `cp.len() != t.len()`, `mu_out.len() != t.len()`, or
    /// `kappa_out.len() != t.len()`.
    pub fn eval_soa_cp(&self, t: &[f64], cp: &[f64], mu_out: &mut [f64], kappa_out: &mut [f64]) {
        assert_eq!(cp.len(), t.len(), "eval_soa_cp: cp length must match t");
        assert_eq!(mu_out.len(), t.len(), "eval_soa_cp: mu_out length must match t");
        assert_eq!(kappa_out.len(), t.len(), "eval_soa_cp: kappa_out length must match t");
        let pr = self.prandtl.0;
        match self.viscosity {
            ViscosityLaw::Constant(mu_c) => {
                mu_out.fill(mu_c);
                for (&cpi, ko) in cp.iter().zip(kappa_out.iter_mut()) {
                    *ko = mu_c * cpi / pr;
                }
            }
            ViscosityLaw::Sutherland(params) => {
                for (((&ti, &cpi), mo), ko) in t
                    .iter()
                    .zip(cp.iter())
                    .zip(mu_out.iter_mut())
                    .zip(kappa_out.iter_mut())
                {
                    let mu = params.mu(ti);
                    *mo = mu;
                    *ko = mu * cpi / pr;
                }
            }
        }
    }
}

impl Default for TransportModel {
    fn default() -> Self {
        Self::sutherland_air()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{sutherland_viscosity, thermal_conductivity_pr, IdealGas};

    #[test]
    fn sutherland_air_matches_legacy_bitwise() {
        for &t in &[100.0, 200.0, 288.15, 291.15, 300.0, 600.0, 1200.0, 2263.4] {
            assert_eq!(
                SutherlandParams::AIR.mu(t),
                sutherland_viscosity(t),
                "SutherlandParams::AIR must match sutherland_viscosity bitwise at T={t}"
            );
        }
    }

    #[test]
    fn sutherland_air_white_reference_values() {
        // White (2006) Table 1-2: at T = T_ref = 273.15 K, mu == mu_ref exactly.
        let p = SutherlandParams::AIR_WHITE;
        assert!((p.mu(273.15) - 1.716e-5).abs() < 1e-18);
        // At 300 K: 1.716e-5 * (300/273.15)^1.5 * (383.55 / 410.4) = 1.8459e-5 Pa·s
        let mu_300 = p.mu(300.0);
        assert!((mu_300 - 1.845918e-5).abs() < 1e-10, "mu_300 = {mu_300}");
        // At 1200 K: ~4.62e-5 Pa·s (> 2.5x increase over 300 K)
        let mu_1200 = p.mu(1200.0);
        assert!(mu_1200 / mu_300 > 2.4 && mu_1200 / mu_300 < 2.7);
    }

    #[test]
    fn sutherland_temperature_floor_prevents_nan() {
        let p = SutherlandParams::AIR;
        for &t_bad in &[0.0, -50.0, f64::NAN] {
            let mu = p.mu(t_bad);
            assert!(mu.is_finite() && mu > 0.0, "expected finite positive mu at T={t_bad}, got {mu}");
            assert_eq!(mu, p.mu(p.t_floor));
            assert_eq!(p.dmu_dt(t_bad), 0.0);
        }
    }

    #[test]
    fn sutherland_dmu_dt_matches_central_difference() {
        let p = SutherlandParams::AIR_WHITE;
        for &t in &[200.0, 300.0, 800.0, 2000.0] {
            let dt = 1e-6 * t;
            let fd = (p.mu(t + dt) - p.mu(t - dt)) / (2.0 * dt);
            let exact = p.dmu_dt(t);
            let rel = (exact - fd).abs() / exact.abs();
            assert!(rel < 1e-9, "dmu_dt mismatch at T={t}: exact={exact}, fd={fd}, rel={rel}");
        }
    }

    #[test]
    fn eval_soa_matches_scalar_bitwise_for_sutherland_and_constant() {
        let gas = IdealGas::air();
        let cp = gas.cp_const();
        let temps = [200.0, 291.15, 300.0, 450.0, 900.0, 1800.0, 2500.0];
        let mut mu_out = vec![0.0; temps.len()];
        let mut k_out = vec![0.0; temps.len()];

        // Sutherland mode
        let model_suth = TransportModel::sutherland(SutherlandParams::AIR, Prandtl(0.71));
        model_suth.eval_soa(&temps, cp, &mut mu_out, &mut k_out);
        for (i, &t) in temps.iter().enumerate() {
            let expected_mu = sutherland_viscosity(t);
            let expected_k = thermal_conductivity_pr(expected_mu, gas.gamma, gas.r_gas, Prandtl(0.71));
            assert_eq!(mu_out[i], expected_mu, "mu mismatch at idx {i}");
            assert_eq!(k_out[i], expected_k, "k mismatch at idx {i}");
        }

        // Constant mode
        let model_const = TransportModel::constant(0.025, Prandtl(0.72));
        model_const.eval_soa(&temps, cp, &mut mu_out, &mut k_out);
        for i in 0..temps.len() {
            let expected_k = thermal_conductivity_pr(0.025, gas.gamma, gas.r_gas, Prandtl(0.72));
            assert_eq!(mu_out[i], 0.025);
            assert_eq!(k_out[i], expected_k);
        }
    }

    #[test]
    fn transport_model_derivatives_match_scalar_and_finite_difference() {
        let gas = IdealGas::air();
        let cp = gas.cp_const();
        let suth = TransportModel::sutherland(SutherlandParams::AIR_WHITE, Prandtl(0.71));
        for &t in &[300.0, 900.0, 1800.0] {
            let (mu, dmu) = suth.mu_and_dmu_dt(t);
            let (k, dk) = suth.kappa_and_dkappa_dt(t, cp);
            assert_eq!(mu, suth.mu(t));
            assert_eq!(k, suth.kappa(t, cp));
            let dt = 1e-6 * t;
            let fd_k = (suth.kappa(t + dt, cp) - suth.kappa(t - dt, cp)) / (2.0 * dt);
            assert!((dk - fd_k).abs() / dk.abs() < 1e-9);
            assert!((dmu * cp / 0.71 - dk).abs() < 1e-18);
        }

        let constant = TransportModel::constant(0.02, Prandtl(0.72));
        let (mu_c, dmu_c) = constant.mu_and_dmu_dt(500.0);
        let (k_c, dk_c) = constant.kappa_and_dkappa_dt(500.0, cp);
        assert_eq!(mu_c, 0.02);
        assert_eq!(dmu_c, 0.0);
        assert_eq!(k_c, constant.kappa(500.0, cp));
        assert_eq!(dk_c, 0.0);
    }
}
