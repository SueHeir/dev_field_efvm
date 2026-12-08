//! Moving inflow patch (nozzle exit plane) attached to a prescribed-motion rigid
//! body immersed boundary.
//!
//! A nozzle exit patch is defined in **body-local coordinates** (`local_center`,
//! `local_normal`, `exit_radius`) and attached to a [`MovingRigidBody`](crate::moving_body::MovingRigidBody)
//! by `body_id`. As the body translates (and optionally rotates), the nozzle exit
//! plane moves rigidly with it, and solid ghost cells immediately behind the exit
//! plane are populated with the nozzle exit state (in the world frame,
//! `u_exit_world = v_nozzle_body + V_exit_rel * n_exit`) instead of the no-slip
//! wall mirror.
//!
//! Fluxes across fluid↔nozzle faces are then evaluated by the solver's own
//! Riemann flux scheme (HLLC, Rusanov, AUSM+-up), so sonic and supersonic
//! underexpanded jets, Prandtl-Meyer expansion fans, Mach diamonds, and ground
//! impingement are handled natively and conservatively.
//!
//! Two thermodynamic specifications are supported via [`NozzleStateSpec`]:
//! - [`NozzleStateSpec::ExitState`]: direct exit primitives `(rho, p, T, V_exit_rel)`.
//! - [`NozzleStateSpec::TotalConditions`]: chamber stagnation `(p0, T0)` and exit
//!   Mach number `M_exit >= 1.0`, expanded isentropically using the active
//!   [`IdealGas`] `(gamma, R)`.

use crate::moving_body::RigidPose;
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_state::{ConsVar, PrimVar};
use field_core::Vec3;

/// Thermodynamic and kinematic specification of a nozzle exit plane.
#[derive(Debug, Clone, Copy)]
pub enum NozzleStateSpec {
    /// Directly prescribed static exit state and exhaust speed relative to the
    /// moving body along the nozzle outward normal.
    ExitState {
        /// Exit static density \[kg/m^3\] (must be > 0).
        rho: f64,
        /// Exit static pressure \[Pa\] (must be > 0).
        p: f64,
        /// Exit static temperature \[K\] (must be > 0).
        t: f64,
        /// Exhaust speed relative to the body along `local_normal` \[m/s\] (>= 0).
        exit_speed_rel: f64,
    },
    /// Prescribed chamber stagnation conditions `(p0, t0)` and exit Mach number
    /// `mach_exit` (typically `1.0` for a sonic throat or `> 1.0` for a supersonic
    /// underexpanded nozzle). Static exit state is computed from exact 1-D
    /// isentropic ideal-gas relations:
    ///
    /// ```text
    /// T_e   = T_0 / (1 + 0.5 * (gamma - 1) * M_e^2)
    /// p_e   = p_0 * (T_e / T_0)^(gamma / (gamma - 1))
    /// rho_e = p_e / (R * T_e)
    /// V_e   = M_e * sqrt(gamma * R * T_e)
    /// ```
    TotalConditions {
        /// Chamber stagnation pressure `p_0` \[Pa\] (must be > 0).
        p0: f64,
        /// Chamber stagnation temperature `T_0` \[K\] (must be > 0).
        t0: f64,
        /// Design exit Mach number `M_e` (must be > 0; `>= 1.0` for sonic/supersonic).
        mach_exit: f64,
    },
}

impl NozzleStateSpec {
    /// Evaluate the static exit primitives `(rho_e, p_e, T_e)` and relative
    /// exhaust speed `V_e_rel` \[m/s\] for the given ideal gas.
    pub fn evaluate(&self, gas: &IdealGas) -> (f64, f64, f64, f64) {
        match *self {
            Self::ExitState {
                rho,
                p,
                t,
                exit_speed_rel,
            } => {
                debug_assert!(rho > 0.0 && p > 0.0 && t > 0.0);
                (rho, p, t, exit_speed_rel)
            }
            Self::TotalConditions { p0, t0, mach_exit } => {
                debug_assert!(p0 > 0.0 && t0 > 0.0 && mach_exit > 0.0);
                let g = gas.gamma;
                let factor = 1.0 + 0.5 * (g - 1.0) * mach_exit * mach_exit;
                let t_e = t0 / factor;
                let p_e = p0 * (t_e / t0).powf(g / (g - 1.0));
                let rho_e = p_e / (gas.r_gas * t_e);
                let a_e = (g * gas.r_gas * t_e).sqrt();
                let v_rel = mach_exit * a_e;
                (rho_e, p_e, t_e, v_rel)
            }
        }
    }

    /// Analytic 1-D mass flow rate `mdot = rho_e * V_e_rel * area` \[kg/s\].
    pub fn analytic_mass_flow(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, _, _, v_rel) = self.evaluate(gas);
        rho_e * v_rel * exit_area
    }

    /// Analytic 1-D momentum thrust relative to the body `(rho_e * V_e_rel^2 + p_e) * area` \[N\].
    pub fn analytic_gross_thrust(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, p_e, _, v_rel) = self.evaluate(gas);
        (rho_e * v_rel * v_rel + p_e) * exit_area
    }

    /// Analytic 1-D total enthalpy flux relative to the body `mdot * h0` \[W\].
    pub fn analytic_energy_flux_rel(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, p_e, _, v_rel) = self.evaluate(gas);
        let rho_e_int = p_e / (gas.gamma - 1.0);
        let rho_e_tot = rho_e_int + 0.5 * rho_e * v_rel * v_rel;
        (rho_e_tot + p_e) * v_rel * exit_area
    }

    /// Build the world-frame conserved exit state given the nozzle's rigid-body
    /// velocity `v_nozzle` and unit outward exhaust direction `n_world`.
    pub fn world_cons(&self, gas: &IdealGas, eos: &dyn Eos, v_nozzle: Vec3, n_world: Vec3) -> ConsVar {
        let (rho_e, p_e, t_e, v_rel) = self.evaluate(gas);
        let u = v_nozzle[0] + v_rel * n_world[0];
        let v = v_nozzle[1] + v_rel * n_world[1];
        let w = v_nozzle[2] + v_rel * n_world[2];
        eos.prim_to_cons(&PrimVar::new(rho_e, u, v, w, p_e, t_e))
    }
}

/// A nozzle exit plane rigidly attached to a [`MovingRigidBody`](crate::moving_body::MovingRigidBody).
#[derive(Debug, Clone)]
pub struct MovingNozzle {
    /// Index (`id`) of the parent body in [`MovingBodies`](crate::moving_body::MovingBodies).
    pub body_id: u32,
    /// Center of the nozzle exit plane in body-local coordinates \[m\].
    pub local_center: Vec3,
    /// Unit outward exhaust direction in body-local coordinates (normalized on construction).
    pub local_normal: Vec3,
    /// Half-width (in 2-D) or radius (in 3-D) of the nozzle exit aperture \[m\].
    pub exit_radius: f64,
    /// Thermodynamic / exit-state specification.
    pub spec: NozzleStateSpec,
    /// Optional activation window `[t_start, t_end]` (always active if `None`).
    pub active_window: Option<(f64, f64)>,
    /// If `true`, treat the aperture as a 2-D slit in the xy-plane (ignoring z offset).
    pub is_2d: bool,
}

impl MovingNozzle {
    /// Create a new moving nozzle attached to `body_id`.
    pub fn new(
        body_id: u32,
        local_center: Vec3,
        local_normal: Vec3,
        exit_radius: f64,
        spec: NozzleStateSpec,
    ) -> Self {
        let nlen = (local_normal[0] * local_normal[0]
            + local_normal[1] * local_normal[1]
            + local_normal[2] * local_normal[2])
            .sqrt();
        assert!(nlen > 1e-12, "MovingNozzle local_normal must be non-zero");
        assert!(exit_radius > 0.0, "MovingNozzle exit_radius must be positive");
        Self {
            body_id,
            local_center,
            local_normal: [
                local_normal[0] / nlen,
                local_normal[1] / nlen,
                local_normal[2] / nlen,
            ],
            exit_radius,
            spec,
            active_window: None,
            is_2d: true,
        }
    }

    /// Mark this nozzle as a 3-D circular aperture (radial distance includes z).
    pub fn into_3d(mut self) -> Self {
        self.is_2d = false;
        self
    }

    /// Restrict nozzle firing to `t_start <= t <= t_end`.
    pub fn with_active_window(mut self, t_start: f64, t_end: f64) -> Self {
        self.active_window = Some((t_start, t_end));
        self
    }

    /// Whether the nozzle is active at simulation time `t`.
    #[inline]
    pub fn is_active(&self, t: f64) -> bool {
        match self.active_window {
            Some((t0, t1)) => t >= t0 && t <= t1,
            None => true,
        }
    }

    /// World-frame center of the nozzle exit plane for the given parent `pose`.
    #[inline]
    pub fn world_center(&self, pose: &RigidPose) -> Vec3 {
        pose.local_to_world(self.local_center)
    }

    /// World-frame unit exhaust direction for the given parent `pose`.
    #[inline]
    pub fn world_normal(&self, pose: &RigidPose) -> Vec3 {
        pose.local_dir_to_world(self.local_normal)
    }

    /// World-frame rigid-body velocity of the nozzle exit center.
    #[inline]
    pub fn world_velocity(&self, pose: &RigidPose) -> Vec3 {
        pose.wall_velocity(self.world_center(pose))
    }

    /// Test whether a solid ghost cell at `cell_center` (with outward surface
    /// normal `cell_normal` and characteristic cell spacing `h`) belongs to this
    /// nozzle's exit emitter band.
    ///
    /// A solid ghost cell belongs to the nozzle if:
    /// 1. Its outward normal aligns with the nozzle exhaust normal (`n_cell · n_e > 0.5`).
    /// 2. Its axial coordinate `s = (x_c - x_e) · n_e` lies within `[-1.5 * h, 0.5 * h]`
    ///    (just behind the exit plane, inside the solid body).
    /// 3. Its transverse distance from the nozzle axis is `<= exit_radius`.
    #[inline]
    pub fn contains_ghost_cell(
        &self,
        pose: &RigidPose,
        cell_center: Vec3,
        cell_normal: Vec3,
        h: f64,
    ) -> bool {
        let xe = self.world_center(pose);
        let ne = self.world_normal(pose);
        let align = cell_normal[0] * ne[0] + cell_normal[1] * ne[1] + cell_normal[2] * ne[2];
        if align <= 0.5 {
            return false;
        }
        let d = [
            cell_center[0] - xe[0],
            cell_center[1] - xe[1],
            if self.is_2d { 0.0 } else { cell_center[2] - xe[2] },
        ];
        let s = d[0] * ne[0] + d[1] * ne[1] + d[2] * ne[2];
        if s < -1.5 * h || s > 0.5 * h {
            return false;
        }
        let tx = d[0] - s * ne[0];
        let ty = d[1] - s * ne[1];
        let tz = if self.is_2d { 0.0 } else { d[2] - s * ne[2] };
        let r_perp = (tx * tx + ty * ty + tz * tz).sqrt();
        r_perp <= self.exit_radius
    }
}

/// Resource holding all moving nozzles attached to immersed rigid bodies.
#[derive(Debug, Default, Clone)]
pub struct MovingNozzles(pub Vec<MovingNozzle>);

/// Metadata for one solid ghost cell currently acting as a moving nozzle emitter.
#[derive(Debug, Clone, Copy)]
pub struct NozzleGhostInfo {
    /// Index of the nozzle in [`MovingNozzles`].
    pub nozzle_id: u32,
    /// Parent body id.
    pub body_id: u32,
    /// World-frame exhaust normal.
    pub exhaust_normal: Vec3,
}

/// Active solid ghost cells overridden by moving nozzle exit states, rebuilt
/// whenever the moving bodies advance.
#[derive(Debug, Default, Clone)]
pub struct MovingNozzleCells {
    /// `(cell_index, info)` for every owned solid cell acting as a nozzle ghost.
    pub cells: Vec<(usize, NozzleGhostInfo)>,
    /// Fast O(1) lookup flag indexed by raw cell index (sized to `mesh.n_cells_total()`),
    /// used by the budget flux integrator to distinguish nozzle faces from solid wall faces.
    pub is_nozzle_cell: Vec<bool>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moving_body::RigidPose;

    #[test]
    fn isentropic_total_conditions_sonic_and_supersonic() {
        let gas = IdealGas::air();
        // Sonic throat M = 1.0, gamma = 1.4:
        // T_e / T_0 = 1 / 1.2 = 5/6, p_e / p_0 = (5/6)^3.5 = 0.5282817877...
        let sonic = NozzleStateSpec::TotalConditions {
            p0: 200_000.0,
            t0: 1200.0,
            mach_exit: 1.0,
        };
        let (rho_e, p_e, t_e, v_rel) = sonic.evaluate(&gas);
        assert!((t_e / 1200.0 - 5.0 / 6.0).abs() < 1e-12);
        assert!((p_e / 200_000.0 - (5.0_f64 / 6.0).powf(3.5)).abs() < 1e-12);
        assert!((rho_e - p_e / (gas.r_gas * t_e)).abs() < 1e-12);
        let a_e = (gas.gamma * gas.r_gas * t_e).sqrt();
        assert!((v_rel - a_e).abs() < 1e-10);

        // Supersonic M = 2.0: T_e / T_0 = 1 / 1.8 = 5/9
        let sup = NozzleStateSpec::TotalConditions {
            p0: 500_000.0,
            t0: 2500.0,
            mach_exit: 2.0,
        };
        let (rho_s, p_s, t_s, v_s) = sup.evaluate(&gas);
        assert!((t_s - 2500.0 / 1.8).abs() < 1e-10);
        assert!((p_s - 500_000.0 * (1.0_f64 / 1.8).powf(3.5)).abs() < 1e-6);
        assert!(rho_s > 0.0 && v_s > 2.0 * (gas.gamma * gas.r_gas * t_s).sqrt() - 1e-9);
    }

    #[test]
    fn nozzle_velocity_galilean_composition() {
        let gas = IdealGas::air();
        let spec = NozzleStateSpec::ExitState {
            rho: 1.0,
            p: 100_000.0,
            t: 100_000.0 / gas.r_gas,
            exit_speed_rel: 500.0,
        };
        let noz = MovingNozzle::new(0, [0.0, -0.5, 0.0], [0.0, -1.0, 0.0], 0.1, spec);
        let pose = RigidPose::translating([2.0, 3.0, 0.0], [0.0, -15.0, 0.0]);
        let u_cons = spec.world_cons(&gas, &gas, noz.world_velocity(&pose), noz.world_normal(&pose));
        let vel = u_cons.velocity();
        assert!(vel[0].abs() < 1e-12);
        assert!((vel[1] - (-515.0)).abs() < 1e-10);
        assert!(vel[2].abs() < 1e-12);
    }

    #[test]
    fn nozzle_contains_ghost_cell_follows_body_pose() {
        let spec = NozzleStateSpec::TotalConditions {
            p0: 100_000.0,
            t0: 1000.0,
            mach_exit: 1.5,
        };
        let noz = MovingNozzle::new(0, [0.0, -0.5, 0.0], [0.0, -1.0, 0.0], 0.15, spec);
        let pose = RigidPose::translating([1.0, 2.0, 0.0], [0.0, -5.0, 0.0]);
        let h = 0.05;
        // Center of exit plane is at (1.0, 1.5, 0.0); a solid cell just above it at (1.05, 1.52, 0.0)
        // with outward normal (0, -1, 0) has s = -0.02 in [-0.075, 0.025] and r_perp = 0.05 <= 0.15.
        assert!(noz.contains_ghost_cell(&pose, [1.05, 1.52, 0.0], [0.0, -1.0, 0.0], h));
        // Outside exit radius
        assert!(!noz.contains_ghost_cell(&pose, [1.25, 1.52, 0.0], [0.0, -1.0, 0.0], h));
        // Wrong normal (side wall of vehicle)
        assert!(!noz.contains_ghost_cell(&pose, [1.05, 1.52, 0.0], [1.0, 0.0, 0.0], h));
    }
}
