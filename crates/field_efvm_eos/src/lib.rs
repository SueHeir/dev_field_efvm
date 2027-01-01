//! Equation of state and transport: ideal gas with Sutherland viscosity.
//!
//! Pure functions of [`ConsVar`]/[`PrimVar`] — no mesh, no substrate types. This
//! is the dev_field_efvm analog of DIRT's material/constitutive layer (`MaterialTable`):
//! the physics of "given state, what are pressure / temperature / sound speed /
//! transport coefficients", swappable behind the [`Eos`] trait.
//!
//! [`gasdynamics`] sits in the same layer: the exact closed-form normal-shock,
//! Rankine-Hugoniot and Rayleigh-pitot relations, which are algebra in
//! `(M, gamma)` and are what the hypersonic benchmarks build their analytic
//! reference states and normalisations from.

use field_efvm_state::{ConsVar, PrimVar};
use std::sync::Arc;

pub mod equilibrium_air;
pub use equilibrium_air::{
    normal_shock_equilibrium_air, EquilibriumAir, NormalShockEq, E0_RP1181, P0_RP1181,
    RHO0_RP1181, R_AIR_RP1181, T0_RP1181,
};
pub mod gasdynamics;
pub mod kinetics;
pub use kinetics::{
    HomogeneousReactionNetwork, IntegrationStats, IntegrationStatus, Reaction, StiffIntegratorConfig,
};
pub mod multispecies;
pub use multispecies::{
    ElementSpec, MultiSpeciesMixtureEos, Nasa7Interval, SpeciesThermo, MAX_ELEMENTS, M_ATOM_C,
    M_ATOM_N, M_ATOM_O, P_REF_NASA7,
};
pub mod thermally_perfect;
pub use thermally_perfect::{
    normal_shock_thermally_perfect, ExactRiemannTp, Nasa9Interval, NormalShockTp, RiemannStateTp,
    ThermallyPerfectGas, R_UNIVERSAL_NASA,
};
pub mod transport;
pub use transport::{SutherlandParams, TransportModel, ViscosityLaw};

/// The active equation of state as a GRASS resource (`Res<EosResource>`). Lives
/// here, with the EOS, so both the solver and the boundary conditions can read it
/// without either depending on the other.
pub struct EosResource(pub Arc<dyn Eos>);

/// Equation of state interface. New gas models (thermally perfect, real gas,
/// multi-species) add another impl without touching the solver.
pub trait Eos {
    fn cons_to_prim(&self, u: &ConsVar) -> PrimVar;
    fn prim_to_cons(&self, p: &PrimVar) -> ConsVar;
    fn pressure(&self, u: &ConsVar) -> f64;
    fn sound_speed(&self, u: &ConsVar) -> f64;

    /// Specific gas constant `R` [J/(kg·K)].
    fn r_gas(&self) -> f64;
    /// Whether `c_p` is the same at every state, so that closed isentropic formulas hold.
    fn is_calorically_perfect(&self) -> bool {
        false
    }
    /// Isobaric specific heat `c_p(T)` [J/(kg·K)].
    fn cp(&self, t: f64) -> f64;
    /// Isochoric specific heat `c_v(T) = c_p(T) - R` [J/(kg·K)].
    fn cv(&self, t: f64) -> f64 {
        self.cp(t) - self.r_gas()
    }
    /// Local ratio of specific heats `γ(T) = c_p(T) / c_v(T)`.
    fn gamma(&self, t: f64) -> f64 {
        self.cp(t) / self.cv(t)
    }
    /// Specific sensible enthalpy `h(T)` [J/kg] with `dh/dT = c_p(T)`.
    fn enthalpy(&self, t: f64) -> f64;
    /// Specific sensible internal energy `e(T) = h(T) - R T` [J/kg] with `de/dT = c_v(T)`.
    fn internal_energy(&self, t: f64) -> f64 {
        self.enthalpy(t) - self.r_gas() * t
    }
    /// Static temperature `T` [K] from conserved state `u`.
    fn temperature(&self, u: &ConsVar) -> f64 {
        self.cons_to_prim(u).t
    }
    /// State-dependent isobaric specific heat `c_p(u)` [J/(kg·K)].
    ///
    /// Defaults to `self.cp(self.temperature(u))` for calorically and thermally
    /// perfect gases. Real-gas EOSes (`EquilibriumAir`) override this to return
    /// `c_p(ρ, e)`.
    fn cp_state(&self, u: &ConsVar) -> f64 {
        self.cp(self.temperature(u))
    }
    /// State-dependent local isentropic exponent `γ_s(u)` (dimensionless).
    ///
    /// Defaults to `self.gamma(self.temperature(u))` for calorically and
    /// thermally perfect gases. Real-gas EOSes (`EquilibriumAir`) override this
    /// to return `ρ a² / p`.
    fn gamma_state(&self, u: &ConsVar) -> f64 {
        self.gamma(self.temperature(u))
    }
    /// Static temperature `T(p, ρ)` [K] given pressure and density.
    ///
    /// Defaults to `p / (ρ R)` for ideal and thermally perfect gases
    /// (bit-for-bit unchanged). Real-gas EOSes override this to account for
    /// variable compressibility `Z(p, ρ)`.
    fn temperature_from_p_rho(&self, p: f64, rho: f64) -> f64 {
        p / (rho * self.r_gas())
    }
    /// Ghost-cell density at an isothermal wall (`p_ghost = p_int`, `T_ghost`)
    /// given the adjacent interior cell `(ρ_int, p_int, T_int)`.
    ///
    /// Defaults to `ρ_int * (T_int / T_ghost)` — bit-for-bit identical to the
    /// constant-`R` reflection formula for ideal and thermally perfect gases.
    /// Real-gas EOSes override this to solve `ρ(p_int, T_ghost)`.
    fn isothermal_wall_ghost_density(
        &self,
        rho_int: f64,
        _p_int: f64,
        t_int: f64,
        t_ghost: f64,
    ) -> f64 {
        rho_int * (t_int / t_ghost)
    }
}

/// Calorically perfect ideal gas.
#[derive(Debug, Clone, Copy)]
pub struct IdealGas {
    /// Ratio of specific heats (cp/cv).
    pub gamma: f64,
    /// Specific gas constant R = cp - cv [J/(kg·K)].
    pub r_gas: f64,
}

impl IdealGas {
    pub fn air() -> Self {
        IdealGas {
            gamma: 1.4,
            r_gas: 287.058,
        }
    }

    /// Constant specific heat at constant pressure `cp = gamma * R / (gamma - 1)` [J/(kg·K)].
    #[inline]
    pub fn cp_const(&self) -> f64 {
        self.gamma * self.r_gas / (self.gamma - 1.0)
    }
}

impl Eos for IdealGas {
    fn cons_to_prim(&self, u: &ConsVar) -> PrimVar {
        let inv_rho = 1.0 / u.rho;
        let vel_u = u.rho_u * inv_rho;
        let vel_v = u.rho_v * inv_rho;
        let vel_w = u.rho_w * inv_rho;
        let ke = 0.5 * u.rho * (vel_u * vel_u + vel_v * vel_v + vel_w * vel_w);
        let p = (self.gamma - 1.0) * (u.rho_e - ke);
        let t = p * inv_rho / self.r_gas;
        PrimVar::new(u.rho, vel_u, vel_v, vel_w, p, t)
    }

    fn prim_to_cons(&self, p: &PrimVar) -> ConsVar {
        let ke = 0.5 * p.rho * (p.u * p.u + p.v * p.v + p.w * p.w);
        let rho_e = p.p / (self.gamma - 1.0) + ke;
        ConsVar::new(p.rho, p.rho * p.u, p.rho * p.v, p.rho * p.w, rho_e)
    }

    fn pressure(&self, u: &ConsVar) -> f64 {
        (self.gamma - 1.0) * (u.rho_e - u.kinetic_energy())
    }

    fn sound_speed(&self, u: &ConsVar) -> f64 {
        let p = self.pressure(u);
        (self.gamma * p / u.rho).sqrt()
    }

    #[inline]
    fn r_gas(&self) -> f64 {
        self.r_gas
    }

    fn is_calorically_perfect(&self) -> bool {
        true
    }

    #[inline]
    fn cp(&self, _t: f64) -> f64 {
        self.gamma * self.r_gas / (self.gamma - 1.0)
    }

    #[inline]
    fn cv(&self, _t: f64) -> f64 {
        self.r_gas / (self.gamma - 1.0)
    }

    #[inline]
    fn gamma(&self, _t: f64) -> f64 {
        self.gamma
    }

    #[inline]
    fn enthalpy(&self, t: f64) -> f64 {
        self.cp(t) * t
    }

    #[inline]
    fn internal_energy(&self, t: f64) -> f64 {
        self.cv(t) * t
    }

    #[inline]
    fn cp_state(&self, _u: &ConsVar) -> f64 {
        self.gamma * self.r_gas / (self.gamma - 1.0)
    }

    #[inline]
    fn gamma_state(&self, _u: &ConsVar) -> f64 {
        self.gamma
    }
}

/// The first property in which `eos` is another gas than `gas`, as a text with both values,
/// or `None` if they are the same gas.
///
/// An equation of state behind `dyn Eos` has no identity to compare, so this compares what
/// it gives: the gas constant, and temperature, pressure, specific heat, sound speed and
/// total energy for moving gas at 300, 1000 and 3000 K and two densities. Two objects are the
/// same gas if all of them agree to `1e-9`, whatever their type. A gas that behaves
/// differently only outside these temperatures is not found.
pub fn gas_difference(gas: &IdealGas, eos: &dyn Eos) -> Option<String> {
    let differ = |name: &str, ideal: f64, other: f64| {
        // Written so that a value that is not a number counts as a difference.
        let same = (ideal - other).abs() <= 1e-9 * ideal.abs();
        (!same).then(|| format!("{name} is {ideal} for the ideal gas and {other} for the other"))
    };
    differ("the gas constant", gas.r_gas, eos.r_gas()).or_else(|| {
        [300.0, 1000.0, 3000.0].into_iter().find_map(|t| {
            [1e-3, 1.0].into_iter().find_map(|rho| {
                let v = 0.5 * (gas.r_gas * t).sqrt();
                let p = PrimVar::new(rho, v, -v, 0.5 * v, rho * gas.r_gas * t, t);
                let u = gas.prim_to_cons(&p);
                let q = eos.cons_to_prim(&u);
                let at = |name: &str| format!("the {name} at {t} K and {rho} kg/m^3");
                differ(&at("temperature"), p.t, q.t)
                    .or_else(|| differ(&at("pressure"), p.p, q.p))
                    .or_else(|| differ(&at("pressure"), p.p, eos.pressure(&u)))
                    .or_else(|| differ(&at("specific heat"), gas.cp(t), eos.cp(t)))
                    .or_else(|| differ(&at("specific heat"), gas.cp_state(&u), eos.cp_state(&u)))
                    .or_else(|| differ(&at("sound speed"), gas.sound_speed(&u), eos.sound_speed(&u)))
                    .or_else(|| differ(&at("total energy"), u.rho_e, eos.prim_to_cons(&p).rho_e))
            })
        })
    })
}

/// Sutherland's law for dynamic viscosity of air.
///
/// `mu(T) = mu_ref * (T / T_ref)^(3/2) * (T_ref + S) / (T + S)`,
/// with `T_ref = 291.15 K`, `mu_ref = 1.827e-5 Pa·s`, `S = 120.0 K`.
pub fn sutherland_viscosity(t: f64) -> f64 {
    const MU_REF: f64 = 1.827e-5;
    const T_REF: f64 = 291.15;
    const S: f64 = 120.0;
    MU_REF * (t / T_REF).powf(1.5) * (T_REF + S) / (t + S)
}

/// Laminar **Prandtl number** `Pr = mu cp / k`, as a GRASS resource
/// (`Res<Prandtl>`), so a case can set the gas's heat-conduction strength
/// independently of its viscosity.
///
/// Default is [`Prandtl::AIR`] = 0.72, which is the value
/// [`thermal_conductivity`] hard-coded before this resource existed, so every
/// pre-existing case is unchanged by its introduction.
///
/// It is a *resource* and not a constant because `Pr` is the one transport
/// parameter the diffusive time-step limit is linear in: the limit carries
/// `max(4/3, gamma/Pr) * mu/rho` (see `field_efvm_solver::diffusive_lambda`), so a gate
/// that wants to prove the limit scales as `1/Pr` has to be able to move it.
/// Low-`Pr` gases (liquid metals, `Pr ~ 0.01`) are also the regime where the
/// conduction term, not the viscous one, sets the step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Prandtl(pub f64);

impl Prandtl {
    /// Air's laminar Prandtl number, 0.72 — the repo-wide default.
    pub const AIR: Prandtl = Prandtl(0.72);
}

impl Default for Prandtl {
    fn default() -> Self {
        Prandtl::AIR
    }
}

/// Thermal conductivity from the Prandtl number: `k = mu * cp / Pr`, at air's
/// `Pr = 0.72` ([`Prandtl::AIR`]).
///
/// Kept as the two-argument form so pre-existing call sites and tests are
/// untouched; [`thermal_conductivity_pr`] is the one that takes `Pr`.
pub fn thermal_conductivity(mu: f64, gamma: f64, r_gas: f64) -> f64 {
    thermal_conductivity_pr(mu, gamma, r_gas, Prandtl::AIR)
}

/// Thermal conductivity at an arbitrary Prandtl number: `k = mu * cp / Pr` with
/// `cp = gamma * R / (gamma - 1)`.
///
/// This is the *definition* of the Prandtl number rearranged, and it is the same
/// relation `field_efvm_solver::diffusive_lambda` uses to turn `Pr` into the energy
/// equation's diffusivity. See the "heat conductivity given by `kappa = Cp mu /
/// Pr`" of Eq. (7), p. 2 of arXiv:2204.00393v1.
pub fn thermal_conductivity_pr(mu: f64, gamma: f64, r_gas: f64, pr: Prandtl) -> f64 {
    let cp = gamma * r_gas / (gamma - 1.0);
    mu * cp / pr.0
}

/// Thermal conductivity from dynamic viscosity `mu`, local isobaric specific
/// heat `cp(T)`, and Prandtl number `Pr`: `k = mu * cp / Pr`.
///
/// For a calorically perfect gas (`cp = gamma * R / (gamma - 1)`), this is
/// bit-for-bit identical to [`thermal_conductivity_pr`]. For a thermally
/// perfect gas, `cp = eos.cp(T)` captures the temperature dependence of `c_p(T)`
/// consistently with the energy equation.
#[inline]
pub fn thermal_conductivity_cp(mu: f64, cp: f64, pr: Prandtl) -> f64 {
    mu * cp / pr.0
}

/// Dynamic-viscosity transport model, selected per case as a GRASS resource
/// (`Res<Viscosity>`). `Sutherland` is air's physical `μ(T)`; `Constant` pins `μ`
/// so a case can target a chosen Reynolds number `Re = ρ U L / μ` directly.
///
/// The constant option is what makes incompressible-limit validations tractable in
/// a *compressible* solver: to resolve, say, `Re = 20` past a cylinder at a sane
/// Mach number you need `μ ≈ O(0.1)`, ~10⁴× air's physical `1.8e-5 Pa·s`. It is
/// equally the knob the DEM–CFD drag closure needs to set a particle Reynolds
/// number. Default is [`Viscosity::Sutherland`], so existing air cases are
/// unchanged.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub enum Viscosity {
    /// Air's Sutherland law `μ(T)` (the physical default).
    #[default]
    Sutherland,
    /// A fixed dynamic viscosity `μ` [Pa·s], independent of temperature.
    Constant(f64),
}

impl Viscosity {
    /// Dynamic viscosity `μ` at temperature `t` (K).
    #[inline]
    pub fn mu(&self, t: f64) -> f64 {
        match self {
            Viscosity::Sutherland => sutherland_viscosity(t),
            Viscosity::Constant(mu) => *mu,
        }
    }
}

/// Stefan–Boltzmann constant `σ` [W/(m²·K⁴)] (2019 SI CODATA value:
/// `2 π⁵ k_B⁴ / (15 h³ c²)`).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Diagnostic output of the damped Newton radiative-equilibrium surface
/// temperature solve ([`solve_radiative_equilibrium_detailed`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadiativeEqSolveResult {
    /// Converged wall surface temperature `T_w` (K).
    pub t_wall: f64,
    /// Final energy-balance residual `ε σ (T_w⁴ - T_amb⁴) - (k / dn) (T_fluid - T_w)` [W/m²].
    pub residual: f64,
    /// Number of damped Newton iterations taken.
    pub iterations: u32,
    /// Whether the residual and step tolerances were met within the iteration budget.
    pub converged: bool,
}

/// Solve the radiative-equilibrium surface energy balance for the wall
/// temperature `T_w` (K) using damped Newton iteration:
///
/// ```text
///   (kappa / dn_wall) * (t_fluid - T_w) = emissivity * sigma * (T_w^4 - t_ambient^4)
/// ```
///
/// Rearranging gives the strictly increasing, convex quartic
/// `f(T_w) = a T_w^4 + b T_w - c = 0` with `a = emissivity * sigma >= 0`,
/// `b = kappa / dn_wall > 0`, and `c = b * t_fluid + a * t_ambient^4 > 0`.
/// Because `f(0) = -c < 0` and `f'(T_w) = 4 a T_w^3 + b > 0` for all `T_w >= 0`,
/// the equation has a unique positive root `T_w^*`.
///
/// Starting from the tight analytic upper bound `min(c / b, (c / a)^(1/4))`
/// (or an explicit positive `initial_guess` when provided), each Newton step is
/// guarded by backtracking line-search damping (`alpha *= 0.5`) so iterates
/// remain strictly positive and reduce `|f(T_w)|` monotonically, with a
/// maintained bracket `[t_lo, t_hi]` as an unconditional safeguard.
pub fn solve_radiative_equilibrium_from_guess(
    t_fluid: f64,
    kappa: f64,
    dn_wall: f64,
    emissivity: f64,
    t_ambient: f64,
    initial_guess: Option<f64>,
) -> RadiativeEqSolveResult {
    assert!(
        t_fluid > 0.0 && t_fluid.is_finite(),
        "t_fluid must be positive and finite, got {t_fluid}"
    );
    assert!(
        kappa > 0.0 && kappa.is_finite(),
        "kappa must be positive and finite, got {kappa}"
    );
    assert!(
        dn_wall > 0.0 && dn_wall.is_finite(),
        "dn_wall must be positive and finite, got {dn_wall}"
    );
    assert!(
        (0.0..=1.0).contains(&emissivity) && emissivity.is_finite(),
        "emissivity must be in [0, 1], got {emissivity}"
    );
    assert!(
        t_ambient >= 0.0 && t_ambient.is_finite(),
        "t_ambient must be non-negative and finite, got {t_ambient}"
    );

    let a = emissivity * STEFAN_BOLTZMANN;
    let b = kappa / dn_wall;
    if a == 0.0 || (t_fluid - t_ambient).abs() == 0.0 {
        return RadiativeEqSolveResult {
            t_wall: t_fluid,
            residual: 0.0,
            iterations: 0,
            converged: true,
        };
    }

    let t_amb4 = t_ambient * t_ambient * t_ambient * t_ambient;
    let c = b * t_fluid + a * t_amb4;
    let eval = |tw: f64| -> f64 {
        let tw2 = tw * tw;
        a * (tw2 * tw2) + b * tw - c
    };

    // Exact analytic bracket: both `a T_w^4 <= c` and `b T_w <= c`, so
    // `T_w^* <= t_hi_bound = min(c / b, (c / a)^(1/4))`. Moreover at
    // `0.5 * t_hi_bound`, `a (0.5 t_hi)^4 + b (0.5 t_hi) <= (1/16 + 1/2) c < c`,
    // so `0.5 * t_hi_bound` is strictly below the root.
    let mut t_hi = (c / b).min((c / a).powf(0.25));
    let mut t_lo = 0.5 * t_hi;

    let mut t = match initial_guess {
        Some(g) if g > 0.0 && g.is_finite() => g,
        _ => t_hi,
    };

    let scale = c.max(1.0);
    const MAX_ITERS: u32 = 64;
    const RES_TOL: f64 = 1e-13;
    const STEP_TOL: f64 = 1e-14;

    let mut iterations = 0u32;
    let mut converged = false;
    let mut res = eval(t);

    for iter in 1..=MAX_ITERS {
        if res.abs() <= RES_TOL * scale {
            converged = true;
            break;
        }
        iterations = iter;
        let df = 4.0 * a * t * t * t + b;
        let dt = res / df;
        let abs_res = res.abs();

        // Backtracking damped Newton step: halve alpha until strictly positive
        // and strictly reducing |f(T_w)|.
        let mut alpha = 1.0_f64;
        let mut t_next = t;
        let mut res_next = res;
        let mut accepted = false;
        for _ in 0..32 {
            let cand = t - alpha * dt;
            if cand > 0.0 && cand.is_finite() {
                let r_cand = eval(cand);
                if r_cand.abs() < abs_res {
                    t_next = cand;
                    res_next = r_cand;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Unconditional bracket bisection fallback.
            t_next = 0.5 * (t_lo + t_hi);
            res_next = eval(t_next);
        }

        if res_next > 0.0 {
            if t_next < t_hi {
                t_hi = t_next;
            }
        } else if t_next > t_lo {
            t_lo = t_next;
        }

        let step_rel = (t_next - t).abs() / t_next.max(1.0);
        t = t_next;
        res = res_next;

        if res.abs() <= RES_TOL * scale || (step_rel <= STEP_TOL && res.abs() <= 1e-11 * scale) {
            converged = true;
            break;
        }
    }

    RadiativeEqSolveResult {
        t_wall: t,
        residual: res,
        iterations,
        converged,
    }
}

/// Detailed damped Newton solve for radiative-equilibrium wall temperature
/// `T_w` (K) starting from the analytic upper bound.
pub fn solve_radiative_equilibrium_detailed(
    t_fluid: f64,
    kappa: f64,
    dn_wall: f64,
    emissivity: f64,
    t_ambient: f64,
) -> RadiativeEqSolveResult {
    solve_radiative_equilibrium_from_guess(t_fluid, kappa, dn_wall, emissivity, t_ambient, None)
}

/// Solve the radiative-equilibrium surface energy balance
/// `(kappa / dn_wall) * (t_fluid - T_w) = emissivity * sigma * (T_w^4 - t_ambient^4)`
/// for `T_w` (K) via damped Newton iteration.
#[inline]
pub fn solve_radiative_equilibrium_temperature(
    t_fluid: f64,
    kappa: f64,
    dn_wall: f64,
    emissivity: f64,
    t_ambient: f64,
) -> f64 {
    solve_radiative_equilibrium_detailed(t_fluid, kappa, dn_wall, emissivity, t_ambient).t_wall
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gas_difference_sees_every_other_gas_and_no_rounding() {
        let air = IdealGas::air();
        assert_eq!(gas_difference(&air, &air), None);
        // Equal up to rounding, as from another way to write the constants.
        let rounded = IdealGas { gamma: 1.4 * (1.0 + 4e-16), r_gas: 287.058 * (1.0 - 4e-16) };
        assert_eq!(gas_difference(&air, &rounded), None);
        let unit = IdealGas { gamma: 1.4, r_gas: 1.0 };
        assert_eq!(gas_difference(&unit, &unit), None);
        for (name, other) in [
            ("constant", &IdealGas { r_gas: 287.06, ..air } as &dyn Eos),
            ("temperature", &IdealGas { gamma: 1.4001, ..air }),
            ("constant", &ThermallyPerfectGas::air()),
            ("constant", &EquilibriumAir::air()),
            ("constant", &IdealGas { r_gas: f64::NAN, ..air }),
            ("temperature", &IdealGas { gamma: f64::NAN, ..air }),
        ] {
            let text = gas_difference(&air, other).expect(name);
            println!("{text}");
            assert!(text.contains(name), "{text}");
        }
        // The gas constant of the fitted air is not what gives the other two away.
        let same_constant = IdealGas { gamma: 1.4, r_gas: ThermallyPerfectGas::air().r_gas() };
        assert!(gas_difference(&same_constant, &ThermallyPerfectGas::air()).is_some());
        let same_constant = IdealGas { gamma: 1.4, r_gas: EquilibriumAir::air().r_gas() };
        assert!(gas_difference(&same_constant, &EquilibriumAir::air()).is_some());
    }

    #[test]
    fn cons_prim_roundtrip() {
        let eos = IdealGas::air();
        let t = 101325.0 / (1.225 * 287.058);
        let prim = PrimVar::new(1.225, 100.0, 0.0, 0.0, 101325.0, t);
        let cons = eos.prim_to_cons(&prim);
        let prim2 = eos.cons_to_prim(&cons);
        assert!((prim2.rho - prim.rho).abs() < 1e-10);
        assert!((prim2.u - prim.u).abs() < 1e-10);
        assert!((prim2.p - prim.p).abs() < 1e-6);
        assert!((prim2.t - prim.t).abs() < 1e-6);
    }

    #[test]
    fn sound_speed_air() {
        let eos = IdealGas::air();
        let prim = PrimVar::new(1.225, 0.0, 0.0, 0.0, 101325.0, 288.15);
        let cons = eos.prim_to_cons(&prim);
        assert!((eos.sound_speed(&cons) - 340.3).abs() < 1.0);
    }

    #[test]
    fn sutherland_and_conductivity() {
        let mu = sutherland_viscosity(288.15);
        assert!((mu - 1.8e-5).abs() < 1e-6);
        let k = thermal_conductivity(mu, 1.4, 287.058);
        assert!(k > 0.02 && k < 0.03);
    }

    #[test]
    fn radiative_eq_adiabatic_limit_recovers_t_fluid() {
        let res = solve_radiative_equilibrium_detailed(1800.0, 0.1, 1e-3, 0.0, 0.0);
        assert!(res.converged);
        assert_eq!(res.iterations, 0);
        assert!((res.t_wall - 1800.0).abs() < 1e-15);
        assert_eq!(res.residual, 0.0);
    }

    #[test]
    fn radiative_eq_ambient_equilibrium_recovers_t_fluid() {
        let res = solve_radiative_equilibrium_detailed(500.0, 0.5, 1e-2, 0.85, 500.0);
        assert!(res.converged);
        assert!((res.t_wall - 500.0).abs() < 1e-15);
    }

    #[test]
    fn radiative_eq_exact_flux_balance_across_biot_regimes() {
        // Sweep radiative Biot number Bi_rad = eps * sigma * T_f^3 * dn / k
        // over 12 orders of magnitude from conduction-dominated to radiation-dominated.
        let t_fluid = 2000.0;
        let eps = 0.85;
        for &kappa in &[1e5, 1e3, 1e1, 1e-1, 1e-3, 1e-5] {
            let dn = 0.05;
            let res = solve_radiative_equilibrium_detailed(t_fluid, kappa, dn, eps, 0.0);
            assert!(res.converged, "failed to converge at kappa={kappa}: {res:?}");
            assert!(res.t_wall > 0.0 && res.t_wall < t_fluid);
            let q_conv = (kappa / dn) * (t_fluid - res.t_wall);
            let q_rad = eps * STEFAN_BOLTZMANN * res.t_wall.powi(4);
            let rel_err = (q_conv - q_rad).abs() / q_rad.max(1e-30);
            assert!(
                rel_err < 1e-12,
                "kappa={kappa}: q_conv={q_conv:.6e} vs q_rad={q_rad:.6e} (rel={rel_err:.3e})"
            );
            assert!(
                res.iterations <= 12,
                "expected fast quadratic convergence from analytic upper bound, took {} iters",
                res.iterations
            );
        }
    }

    #[test]
    fn radiative_eq_finite_ambient_heating_and_cooling() {
        // Cooling wall: T_fluid > T_amb => T_amb < T_w < T_fluid
        let r_cool = solve_radiative_equilibrium_detailed(2000.0, 100.0, 0.1, 0.85, 500.0);
        assert!(r_cool.converged);
        assert!(r_cool.t_wall > 500.0 && r_cool.t_wall < 2000.0);
        let q_conv = (100.0 / 0.1) * (2000.0 - r_cool.t_wall);
        let q_rad = 0.85 * STEFAN_BOLTZMANN * (r_cool.t_wall.powi(4) - 500.0_f64.powi(4));
        assert!((q_conv - q_rad).abs() / q_rad.abs() < 1e-12);

        // Heating wall: T_fluid < T_amb => T_fluid < T_w < T_amb
        let r_heat = solve_radiative_equilibrium_detailed(300.0, 10.0, 0.1, 0.9, 1200.0);
        assert!(r_heat.converged);
        assert!(r_heat.t_wall > 300.0 && r_heat.t_wall < 1200.0);
        let q_conv_h = (10.0 / 0.1) * (300.0 - r_heat.t_wall);
        let q_rad_h = 0.9 * STEFAN_BOLTZMANN * (r_heat.t_wall.powi(4) - 1200.0_f64.powi(4));
        assert!((q_conv_h - q_rad_h).abs() / q_rad_h.abs() < 1e-12);
    }

    #[test]
    fn radiative_eq_damping_recovers_from_poor_initial_guesses() {
        let exact = solve_radiative_equilibrium_temperature(2000.0, 280.0, 0.05, 0.85, 0.0);
        for &bad_guess in &[1e-3, 1.0, 50.0, 5e4, 1e6] {
            let res = solve_radiative_equilibrium_from_guess(
                2000.0,
                280.0,
                0.05,
                0.85,
                0.0,
                Some(bad_guess),
            );
            assert!(res.converged, "failed from bad_guess={bad_guess}: {res:?}");
            assert!(
                (res.t_wall - exact).abs() / exact < 1e-12,
                "bad_guess={bad_guess}: got {}, expected {exact}",
                res.t_wall
            );
        }
    }
}
