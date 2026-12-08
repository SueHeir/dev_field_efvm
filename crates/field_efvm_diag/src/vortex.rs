//! Exact analytic Shu (1998) 2-D isentropic vortex solution.
//!
//! Nondimensional (`rho_inf = p_inf = T_inf = 1`, `r_gas = 1`), centered at
//! `(0.5 * domain, 0.5 * domain)` at `t = 0` and advected by `(mean_u, mean_v)`.
//! Used by `isentropic_vortex`, `bench_cfl_consistency`, `bench_verification`,
//! and `test_cfd`'s `p4est_isentropic_vortex_order` gate.

use field_efvm_eos::{Eos, IdealGas};
use field_efvm_state::{ConsVar, PrimVar};

/// Parameters of the 2-D Shu isentropic vortex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShuVortex {
    pub gamma: f64,
    pub beta: f64,
    pub mean_u: f64,
    pub mean_v: f64,
    pub domain: f64,
}

impl ShuVortex {
    /// Textbook Shu (1998) parameters: `gamma = 1.4`, `beta = 5.0`,
    /// `(mean_u, mean_v) = (1.0, 1.0)`, `domain = 10.0`.
    pub const STANDARD: Self = Self {
        gamma: 1.4,
        beta: 5.0,
        mean_u: 1.0,
        mean_v: 1.0,
        domain: 10.0,
    };

    /// Evaluate the exact conserved state at time `t` and spatial point `x`.
    pub fn state(&self, t: f64, x: [f64; 3]) -> ConsVar {
        let eos = IdealGas {
            gamma: self.gamma,
            r_gas: 1.0,
        };
        let cx = 0.5 * self.domain + self.mean_u * t;
        let cy = 0.5 * self.domain + self.mean_v * t;
        let dx = x[0] - cx;
        let dy = x[1] - cy;
        let r2 = dx * dx + dy * dy;
        let f = (0.5 * (1.0 - r2)).exp();
        let du = -self.beta / (2.0 * std::f64::consts::PI) * dy * f;
        let dv = self.beta / (2.0 * std::f64::consts::PI) * dx * f;
        let dtemp = -(self.gamma - 1.0) * self.beta * self.beta
            / (8.0 * self.gamma * std::f64::consts::PI.powi(2))
            * (1.0 - r2).exp();
        let temp = 1.0 + dtemp;
        let rho = temp.powf(1.0 / (self.gamma - 1.0));
        let p = rho.powf(self.gamma);
        eos.prim_to_cons(&PrimVar::new(
            rho,
            self.mean_u + du,
            self.mean_v + dv,
            0.0,
            p,
            temp,
        ))
    }
}

/// Evaluate the Shu isentropic vortex conserved state at `(t, x)`.
#[inline]
pub fn vortex_state(v: &ShuVortex, t: f64, x: [f64; 3]) -> ConsVar {
    v.state(t, x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn far_field_approaches_unit_freestream_and_core_is_isentropic() {
        let v = ShuVortex::STANDARD;
        let far = v.state(0.0, [0.0, 0.0, 0.0]);
        assert!((far.rho - 1.0).abs() < 1e-6);
        assert!((far.rho_u / far.rho - 1.0).abs() < 1e-6);

        let core = v.state(0.0, [5.0, 5.0, 0.0]);
        let eos = IdealGas {
            gamma: v.gamma,
            r_gas: 1.0,
        };
        let p = eos.pressure(&core);
        let entropy = p / core.rho.powf(v.gamma);
        assert!((entropy - 1.0).abs() < 1e-14);
        assert!(core.rho < 1.0 && core.rho > 0.0);
    }

    #[test]
    fn vortex_translates_at_mean_velocity() {
        let v = ShuVortex::STANDARD;
        let u0 = v.state(0.0, [5.3, 4.7, 0.0]);
        let u1 = v.state(1.25, [6.55, 5.95, 0.0]);
        assert!((u0.rho - u1.rho).abs() < 1e-14);
        assert!((u0.rho_e - u1.rho_e).abs() < 1e-14);
    }
}
