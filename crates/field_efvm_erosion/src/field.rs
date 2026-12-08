//! The post-processor: a `SurfaceLoads` field → eroded mass flux, surface
//! regression rate, and accumulated crater depth/volume.
//!
//! This layer is pure quadrature and bookkeeping over the station list. It never
//! touches the flow and never moves the mesh, which is what "post-processor"
//! means here and what makes it the right thing to verify against a closed-form
//! shear profile: with `ṁ(τ)` known analytically and the station areas exact, the
//! integral `Ṁ = ∫ ṁ dA` has an exact answer and the only error is the
//! quadrature's.

use field_efvm_surface::{SurfaceLoad, SurfaceLoads};
use field_core::Vec3;

use crate::ErosionLaw;

/// Bulk properties of the eroding surface material.
///
/// `bulk_density` is the *bulk* (in-place) density of the regolith, not the grain
/// density: it converts an eroded mass flux into a surface regression rate, which
/// is the `ρ` in DIGGEM's displacement equation
/// `d = −[C(τ−τ₀)^n/ρ] dt` (Shurtz et al. 2023 Eq. 2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Regolith {
    /// In-place bulk density [kg/m³].
    pub bulk_density: f64,
}

impl Regolith {
    pub fn new(bulk_density: f64) -> Self {
        Regolith { bulk_density }
    }
}

/// Per-station erosion state, index-parallel to the `SurfaceLoads::loads` it was
/// computed from.
#[derive(Debug, Default, Clone)]
pub struct ErosionField {
    /// Station positions, carried so a consumer can use this without the loads.
    pub position: Vec<Vec3>,
    /// Surface element areas [m²].
    pub area: Vec<f64>,
    /// Wall shear magnitude the law was evaluated at [Pa].
    pub shear: Vec<f64>,
    /// Eroded mass flux `ṁ` [kg m⁻² s⁻¹].
    pub mass_flux: Vec<f64>,
    /// Surface regression rate `ṁ/ρ_bulk` [m/s].
    pub regression_rate: Vec<f64>,
    /// `Σ ṁ A` [kg/s] — total mass leaving the probed surface.
    pub total_mass_rate: f64,
    /// `Σ A` over stations with `τ > τ₀` [m²] — the actively eroding footprint.
    pub eroded_area: f64,
    /// `max ṁ` [kg m⁻² s⁻¹].
    pub peak_mass_flux: f64,
    /// `max ṁ/ρ_bulk` [m/s].
    pub peak_regression_rate: f64,
}

impl ErosionField {
    pub fn len(&self) -> usize {
        self.mass_flux.len()
    }
    pub fn is_empty(&self) -> bool {
        self.mass_flux.is_empty()
    }
}

/// Evaluate the law at every station, using each station's own measured gas
/// speed (`SurfaceLoad::gas_speed`, the near-wall speed relative to the wall).
///
/// That is the natural CFD closure for Roberts' `u`: the law's `αu` is the speed
/// the liberated grain reaches, and the gas speed it is a fraction of is the one
/// local to the grain, at the wall. [`erode_with`] takes a different choice when
/// a case needs one (a jet-exit velocity, say, as a fixed reference).
pub fn erode(loads: &SurfaceLoads, law: &ErosionLaw, regolith: &Regolith) -> ErosionField {
    erode_with(loads, law, regolith, |l| l.gas_speed)
}

/// [`erode`] with the gas speed chosen per station by `gas_speed`.
pub fn erode_with<F: Fn(&SurfaceLoad) -> f64>(
    loads: &SurfaceLoads,
    law: &ErosionLaw,
    regolith: &Regolith,
    gas_speed: F,
) -> ErosionField {
    let n = loads.loads.len();
    let mut f = ErosionField {
        position: Vec::with_capacity(n),
        area: Vec::with_capacity(n),
        shear: Vec::with_capacity(n),
        mass_flux: Vec::with_capacity(n),
        regression_rate: Vec::with_capacity(n),
        ..Default::default()
    };
    let inv_rho = if regolith.bulk_density > 0.0 { 1.0 / regolith.bulk_density } else { 0.0 };
    for l in &loads.loads {
        let tau = l.shear_magnitude;
        let mdot = law.mass_flux(tau, gas_speed(l));
        let rate = mdot * inv_rho;
        f.total_mass_rate += mdot * l.area;
        if mdot > 0.0 {
            f.eroded_area += l.area;
        }
        f.peak_mass_flux = f.peak_mass_flux.max(mdot);
        f.peak_regression_rate = f.peak_regression_rate.max(rate);
        f.position.push(l.position);
        f.area.push(l.area);
        f.shear.push(tau);
        f.mass_flux.push(mdot);
        f.regression_rate.push(rate);
    }
    f
}

/// Time-accumulated surface recession, one depth per station.
///
/// This is DIGGEM's Eq. (2) integrated: `d = −[ṁ/ρ] dt`, accumulated into a
/// depth *below* the original surface (so `depth` is positive downward, into the
/// solid). Nothing here moves a mesh — a one-way coupled post-processor is
/// exactly what DIGGEM originally was, and its own stated limitation applies
/// verbatim: the CFD solution "could not account for the changing terrain shape
/// due to crater growth, thereby limiting application to cases which are loosely
/// coupled (very shallow craters)".
#[derive(Debug, Default, Clone)]
pub struct CraterDepth {
    /// Recession below the initial surface at each station [m], positive down.
    pub depth: Vec<f64>,
    /// Station areas [m²], kept so [`volume`](CraterDepth::volume) needs no
    /// second argument.
    pub area: Vec<f64>,
    /// Total eroded mass accumulated [kg].
    pub mass: f64,
    /// Simulated time accumulated [s].
    pub time: f64,
}

impl CraterDepth {
    /// Start from an erosion field's station layout, all depths zero.
    pub fn new(field: &ErosionField) -> Self {
        CraterDepth {
            depth: vec![0.0; field.len()],
            area: field.area.clone(),
            mass: 0.0,
            time: 0.0,
        }
    }

    /// Add `dt` [s] of erosion at the field's current rates (explicit Euler in
    /// time, which is first order and is all a one-way post-processor can claim).
    ///
    /// A station-count change — a remeshed or moving wall — resets the
    /// accumulator rather than silently mis-pairing depths with new stations.
    pub fn accumulate(&mut self, field: &ErosionField, dt: f64) {
        if self.depth.len() != field.len() {
            *self = CraterDepth::new(field);
        }
        for i in 0..field.len() {
            self.depth[i] += field.regression_rate[i] * dt;
        }
        self.area.clone_from(&field.area);
        self.mass += field.total_mass_rate * dt;
        self.time += dt;
    }

    /// Excavated volume `Σ depth · A` [m³].
    pub fn volume(&self) -> f64 {
        self.depth.iter().zip(self.area.iter()).map(|(d, a)| d * a).sum()
    }

    /// Deepest point [m].
    pub fn max_depth(&self) -> f64 {
        self.depth.iter().copied().fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_surface::{SurfaceLoad, SurfaceLoads};

    fn load(tau: f64, area: f64, u: f64) -> SurfaceLoad {
        SurfaceLoad {
            patch: 0,
            position: [0.0; 3],
            normal: [0.0, 1.0, 0.0],
            area,
            pressure: 0.0,
            shear: [tau, 0.0, 0.0],
            shear_magnitude: tau,
            heat_flux: None,
            density: 1.0,
            temperature: 300.0,
            gas_speed: u,
            mu: 1e-5,
            n_samples: 2,
        }
    }

    #[test]
    fn total_mass_rate_is_the_area_weighted_sum_and_skips_sub_threshold() {
        let loads = SurfaceLoads {
            loads: vec![load(10.0, 2.0, 100.0), load(1.0, 3.0, 100.0), load(6.0, 0.5, 100.0)],
            n_missed: 0,
        };
        let law = ErosionLaw::DiggemPowerLaw { c: 0.25, n: 1.0, tau_threshold: 2.0 };
        let f = erode(&loads, &law, &Regolith::new(1500.0));
        // ṁ = 0.25(τ−2): 2.0, 0 (below), 1.0.
        assert!((f.mass_flux[0] - 2.0).abs() < 1e-12);
        assert_eq!(f.mass_flux[1], 0.0);
        assert!((f.mass_flux[2] - 1.0).abs() < 1e-12);
        assert!((f.total_mass_rate - (2.0 * 2.0 + 1.0 * 0.5)).abs() < 1e-12);
        assert!((f.eroded_area - 2.5).abs() < 1e-12);
        assert!((f.peak_mass_flux - 2.0).abs() < 1e-12);
        assert!((f.peak_regression_rate - 2.0 / 1500.0).abs() < 1e-15);
    }

    #[test]
    fn crater_depth_integrates_rate_times_time_and_conserves_mass() {
        let loads = SurfaceLoads { loads: vec![load(10.0, 2.0, 100.0)], n_missed: 0 };
        let law = ErosionLaw::DiggemPowerLaw { c: 0.25, n: 1.0, tau_threshold: 2.0 };
        let rho = 1500.0;
        let f = erode(&loads, &law, &Regolith::new(rho));
        let mut c = CraterDepth::new(&f);
        for _ in 0..10 {
            c.accumulate(&f, 0.1);
        }
        // ṁ = 2 kg/m²/s for 1 s over 2 m² ⇒ 4 kg, depth 2/1500 m.
        assert!((c.time - 1.0).abs() < 1e-12);
        assert!((c.mass - 4.0).abs() < 1e-12);
        assert!((c.max_depth() - 2.0 / rho).abs() < 1e-15);
        // Volume × bulk density must return the accumulated mass.
        assert!((c.volume() * rho - c.mass).abs() < 1e-12, "mass/volume inconsistent");
    }

    #[test]
    fn remeshed_wall_resets_rather_than_mis_pairing() {
        let one = SurfaceLoads { loads: vec![load(10.0, 2.0, 100.0)], n_missed: 0 };
        let two = SurfaceLoads {
            loads: vec![load(10.0, 1.0, 100.0), load(10.0, 1.0, 100.0)],
            n_missed: 0,
        };
        let law = ErosionLaw::DiggemPowerLaw { c: 0.25, n: 1.0, tau_threshold: 2.0 };
        let r = Regolith::new(1000.0);
        let mut c = CraterDepth::new(&erode(&one, &law, &r));
        c.accumulate(&erode(&one, &law, &r), 1.0);
        assert_eq!(c.depth.len(), 1);
        c.accumulate(&erode(&two, &law, &r), 1.0);
        assert_eq!(c.depth.len(), 2);
        assert!((c.time - 1.0).abs() < 1e-12, "reset must restart the clock");
    }

    #[test]
    fn zero_bulk_density_gives_zero_regression_not_infinity() {
        let loads = SurfaceLoads { loads: vec![load(10.0, 1.0, 100.0)], n_missed: 0 };
        let law = ErosionLaw::DiggemPowerLaw { c: 1.0, n: 1.0, tau_threshold: 0.0 };
        let f = erode(&loads, &law, &Regolith::new(0.0));
        assert_eq!(f.regression_rate[0], 0.0);
        assert!(f.total_mass_rate > 0.0);
    }
}
