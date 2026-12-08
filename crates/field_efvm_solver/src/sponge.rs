//! Downstream absorbing sponge layer (`PostUpdate` operator split).
//!
//! Relaxes the conserved state toward a prescribed base flow over
//! `x in [x_start, x_end]` with a quadratic ramp
//! `sigma(x) = sigma * s^2`, `s = ((x - x_start) / (x_end - x_start)).clamp(0, 1)`,
//! and passive per-step blend `f = (sigma(x) * dt).min(1.0)`. Applied only when
//! `SolverState::rk_stage == RkStage::First` so it runs once per completed RK
//! step without disturbing mid-step stage registers.

use field_efvm_eos::{Eos, EosResource};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{FieldRegistry, StructuredMesh};
use grass_scheduler::Res;
use serde::Deserialize;

use crate::{RkStage, SolverState};

/// TOML-deserialisable sponge configuration (`[sponge]`).
#[derive(Debug, Clone, Copy, Default, Deserialize)]
pub struct SpongeCfg {
    pub x_start: f64,
    pub sigma: f64,
}

/// Target base flow that [`OutletSponge`] relaxes toward.
#[derive(Debug, Clone, Copy)]
pub enum SpongeTarget {
    /// Constant conserved freestream state everywhere in the sponge.
    Uniform(ConsVar),
    /// Parabolic 2-D channel profile `u(y) = 4 u_max y (H - y) / H^2` at
    /// constant `(rho, p)` with ideal-gas temperature `T = p / (rho * r_gas)`.
    ParabolicChannel {
        u_max: f64,
        height: f64,
        rho: f64,
        p: f64,
        r_gas: f64,
    },
}

/// Downstream absorbing-layer resource consumed by [`outlet_sponge_system`].
#[derive(Debug, Clone, Copy)]
pub struct OutletSponge {
    pub x_start: f64,
    pub x_end: f64,
    pub sigma: f64,
    pub target: SpongeTarget,
}

impl OutletSponge {
    /// Uniform-freestream absorbing layer.
    pub fn uniform(x_start: f64, x_end: f64, sigma: f64, target: ConsVar) -> Self {
        Self {
            x_start,
            x_end,
            sigma,
            target: SpongeTarget::Uniform(target),
        }
    }

    /// Parabolic-channel absorbing layer.
    #[allow(clippy::too_many_arguments)]
    pub fn parabolic_channel(
        x_start: f64,
        x_end: f64,
        sigma: f64,
        u_max: f64,
        height: f64,
        rho: f64,
        p: f64,
        r_gas: f64,
    ) -> Self {
        Self {
            x_start,
            x_end,
            sigma,
            target: SpongeTarget::ParabolicChannel {
                u_max,
                height,
                rho,
                p,
                r_gas,
            },
        }
    }

    /// Evaluate the target conserved state at cell centroid `c`.
    #[inline]
    pub fn target_state(&self, c: [f64; 3], eos: &dyn Eos) -> ConsVar {
        match self.target {
            SpongeTarget::Uniform(u) => u,
            SpongeTarget::ParabolicChannel {
                u_max,
                height,
                rho,
                p,
                r_gas,
            } => {
                let uy = 4.0 * u_max * c[1] * (height - c[1]) / (height * height);
                eos.prim_to_cons(&PrimVar::new(rho, uy, 0.0, 0.0, p, p / (rho * r_gas)))
            }
        }
    }

    /// Passive per-step relaxation blend factor `f in [0, 1]` at axial position `x`.
    #[inline]
    pub fn blend_factor(&self, x: f64, dt: f64) -> f64 {
        if x < self.x_start || !(self.x_end > self.x_start) {
            return 0.0;
        }
        let s = ((x - self.x_start) / (self.x_end - self.x_start)).clamp(0.0, 1.0);
        (self.sigma * s * s * dt).min(1.0)
    }
}

/// `PostUpdate` (once per completed RK step): relax conserved states inside the
/// downstream sponge `[x_start, x_end]` toward [`OutletSponge::target`].
pub fn outlet_sponge_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    sponge: Res<OutletSponge>,
    sstate: Res<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let ng = mesh.n_ghost();
    let [ni, nj, nk] = mesh.dims();
    let dt = sstate.dt;
    let x0 = sponge.x_start;
    for k in 0..nk {
        let kr = k + ng;
        for j in 0..nj {
            let jr = j + ng;
            for i in 0..ni {
                let ir = i + ng;
                let idx = mesh.idx_raw(ir, jr, kr);
                let c = mesh.cell_centroid(idx);
                if c[0] < x0 {
                    continue;
                }
                let f = sponge.blend_factor(c[0], dt);
                if f <= 0.0 {
                    continue;
                }
                let target = sponge.target_state(c, eos);
                let u = &mut state.u[idx];
                u.rho += f * (target.rho - u.rho);
                u.rho_u += f * (target.rho_u - u.rho_u);
                u.rho_v += f * (target.rho_v - u.rho_v);
                u.rho_w += f * (target.rho_w - u.rho_w);
                u.rho_e += f * (target.rho_e - u.rho_e);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::IdealGas;

    #[test]
    fn blend_factor_is_zero_upstream_and_clamped_to_one() {
        let s = OutletSponge::uniform(1.0, 2.0, 50.0, ConsVar::ZERO);
        assert_eq!(s.blend_factor(0.5, 0.01), 0.0);
        assert!((s.blend_factor(1.5, 0.01) - 0.125).abs() < 1e-12);
        assert_eq!(s.blend_factor(2.0, 0.1), 1.0);
    }

    #[test]
    fn parabolic_target_matches_channel_peak_at_midplane() {
        let eos = IdealGas::air();
        let s = OutletSponge::parabolic_channel(1.0, 2.0, 10.0, 3.0, 0.41, 1.0, 1e5, 287.0);
        let u = s.target_state([1.5, 0.205, 0.0], &eos);
        assert!((u.rho_u / u.rho - 3.0).abs() < 1e-12);
    }
}
