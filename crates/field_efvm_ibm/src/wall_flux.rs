//! Impermeable fluid–solid wall-face inviscid flux consistency for ghost-cell IBM.
//!
//! When an immersed solid boundary uses an isothermal, field-valued,
//! conjugate-heat-transfer (CHT), or radiative-equilibrium thermal condition
//! (`T_w != T_fluid`), the mirrored solid ghost cell has a density
//! `rho_ghost = rho_fluid * (T_fluid / T_ghost)` that differs sharply from the
//! adjacent fluid cell. A standard Riemann flux (`field_efvm_solver::flux_system` or
//! `field_efvm_solver::muscl_flux_system`) evaluated across that fluid–solid face
//! therefore sees a large density jump and injects a spurious diffusive mass
//! and inviscid energy leak into the fluid cell.
//!
//! This module provides allocation-free, positivity-preserving wall-face
//! inviscid flux helpers that replace the spurious fluid–solid inviscid
//! Riemann flux in [`MeshScheduleSet::PostFlux`] while leaving the viscous
//! flux (including isothermal/CHT heat conduction) and any separate surface
//! source terms untouched:
//!
//! - [`exact_wall_pressure`]: exact 1-D Riemann wall-reflection pressure
//!   (Rankine–Hugoniot normal shock for compression into the wall, clamped
//!   isentropic rarefaction for expansion away from the wall).
//! - [`impermeable_wall_inviscid_flux`]: computes the exact zero-mass-flux,
//!   zero-inviscid-energy-flux wall normal flux vector with optional no-slip
//!   tangential momentum damping.
//! - [`correct_solid_wall_inviscid_flux`]: generic [`FvMesh`] `PostFlux`
//!   system matching both 1st-order [`field_efvm_solver::flux_system`] and 2nd-order
//!   [`field_efvm_solver::muscl_flux_system`] bit-for-bit when subtracting the raw
//!   fluid–solid Riemann flux.
//! - [`SolidWallInviscidFluxPluginFor`] / [`SolidWallInviscidFluxPlugin`]:
//!   plug-in wrappers registering [`correct_solid_wall_inviscid_flux`] in
//!   [`MeshScheduleSet::PostFlux`].

use crate::SolidWallVelocity;
use field_efvm_eos::{Eos, EosResource};
use field_efvm_riemann::RiemannFlux;
use field_efvm_solver::{MusclSlopes, RiemannFluxResource};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, UniformMesh, Vec3};
use grass_app::prelude::*;
use grass_scheduler::Res;

/// Minimum value of the isentropic rarefaction sound-speed ratio `c_w / c`
/// in [`exact_wall_pressure`], preventing vacuum or negative wall pressures
/// during strong supersonic expansions away from an immersed wall.
const RAREFACTION_BASE_FLOOR: f64 = 0.05;

/// Positivity floor applied to fluid density, pressure, and sound speed in
/// [`exact_wall_pressure`].
const STATE_FLOOR: f64 = 1e-12;

/// Exact 1-D positivity-preserving Riemann wall-reflection pressure for a
/// fluid state `(rho, p, c)` with normal velocity `u_n_in` directed **into**
/// the solid wall and local isentropic exponent `gamma`.
///
/// - For compression into the wall (`u_n_in >= 0`): returns the exact 1-D
///   Rankine–Hugoniot normal-shock reflection pressure
///   `p_w = p + rho * u_n_in * (g1 + sqrt(g1^2 + c^2))`, where
///   `g1 = 0.25 * (gamma + 1) * u_n_in`.
/// - For expansion away from the wall (`u_n_in < 0`): returns the exact 1-D
///   isentropic rarefaction pressure
///   `p_w = p * (1 + 0.5 * (gamma - 1) * u_n_in / c)^(2 * gamma / (gamma - 1))`,
///   with the base clamped to `[0.05, 1.0]` so strong supersonic expansions
///   never produce zero or negative wall pressure.
///
/// This function is pure scalar arithmetic with no heap allocations and is
/// suitable for future GPU kernel transcription.
#[inline]
pub fn exact_wall_pressure(rho: f64, p: f64, c: f64, u_n_in: f64, gamma: f64) -> f64 {
    let p_pos = p.max(STATE_FLOOR);
    let rho_pos = rho.max(STATE_FLOOR);
    let c_pos = c.max(STATE_FLOOR);
    let gm1 = (gamma - 1.0).max(1e-6);
    if u_n_in >= 0.0 {
        let g1 = 0.25 * (gamma + 1.0) * u_n_in;
        p_pos + rho_pos * u_n_in * (g1 + (g1 * g1 + c_pos * c_pos).sqrt())
    } else {
        let base = (1.0 + 0.5 * gm1 * (u_n_in / c_pos)).clamp(RAREFACTION_BASE_FLOOR, 1.0);
        p_pos * base.powf(2.0 * gamma / gm1)
    }
}

/// Computes the impermeable wall inviscid normal flux vector oriented along
/// `nhat_into_solid` (a unit normal pointing from the fluid cell **into** the
/// solid cell).
///
/// The returned flux always satisfies:
/// - `fn_wall.rho == 0.0` (exact zero wall mass flux),
/// - `fn_wall.rho_e == 0.0` (exact zero inviscid wall energy flux),
/// - normal momentum flux equal to `p_w = exact_wall_pressure(...)`,
/// - tangential momentum flux equal to `(|u_n_in| + c) * rho * u_t` under
///   [`SolidWallVelocity::NoSlip`] (acoustic-speed tangential damping toward
///   the stationary wall) and `0.0` under [`SolidWallVelocity::Slip`].
///
/// Allocation-free; all work stays on the stack.
#[inline]
pub fn impermeable_wall_inviscid_flux(
    u_fluid: &ConsVar,
    eos: &dyn Eos,
    nhat_into_solid: Vec3,
    velocity_bc: SolidWallVelocity,
) -> ConsVar {
    let prim = eos.cons_to_prim(u_fluid);
    let c = eos.sound_speed(u_fluid);
    let gamma = eos.gamma_state(u_fluid);
    let u_n_in =
        prim.u * nhat_into_solid[0] + prim.v * nhat_into_solid[1] + prim.w * nhat_into_solid[2];
    let p_w = exact_wall_pressure(prim.rho, prim.p, c, u_n_in, gamma);

    match velocity_bc {
        SolidWallVelocity::NoSlip => {
            let drag = (u_n_in.abs() + c) * prim.rho;
            let ut0 = prim.u - u_n_in * nhat_into_solid[0];
            let ut1 = prim.v - u_n_in * nhat_into_solid[1];
            let ut2 = prim.w - u_n_in * nhat_into_solid[2];
            ConsVar::new(
                0.0,
                p_w * nhat_into_solid[0] + drag * ut0,
                p_w * nhat_into_solid[1] + drag * ut1,
                p_w * nhat_into_solid[2] + drag * ut2,
                0.0,
            )
        }
        SolidWallVelocity::Slip => ConsVar::new(
            0.0,
            p_w * nhat_into_solid[0],
            p_w * nhat_into_solid[1],
            p_w * nhat_into_solid[2],
            0.0,
        ),
    }
}

/// Reconstructs a cell's conserved state at `face_centroid` from its limited
/// slopes, matching `field_efvm_solver::muscl_flux_system` bit-for-bit.
#[inline]
fn reconstruct_to_face(
    u_self: ConsVar,
    slope: &[ConsVar; 3],
    face_centroid: Vec3,
    cc: Vec3,
) -> ConsVar {
    let mut u = u_self;
    for (axis, sl) in slope.iter().enumerate() {
        let frac = if face_centroid[axis] > cc[axis] {
            0.5
        } else if face_centroid[axis] < cc[axis] {
            -0.5
        } else {
            0.0
        };
        u += *sl * frac;
    }
    u
}

/// `PostFlux` system: replaces the raw inviscid Riemann flux applied across
/// every interior fluid–solid IBM face with the exact mass-conserving,
/// positivity-preserving impermeable wall flux from
/// [`impermeable_wall_inviscid_flux`].
///
/// # Solver compatibility
///
/// - When [`MusclSlopes`] is present and non-empty, left/right face states are
///   reconstructed with the same half-cell slope extrapolation as
///   [`field_efvm_solver::muscl_flux_system`] so the raw flux `fn_old` cancels
///   bit-for-bit.
/// - When [`MusclSlopes`] is absent (or empty), cell-centre states are used,
///   matching [`field_efvm_solver::flux_system`] bit-for-bit.
/// - Respects the optional [`SolidWallVelocity`] resource (defaulting to
///   [`SolidWallVelocity::NoSlip`] when absent).
/// - Leaves all viscous fluxes (`field_efvm_solver::viscous_system`) and any separate
///   surface source terms intact, and never modifies solid-cell RHS entries.
/// - Allocation-free in the per-face hot loop.
pub fn correct_solid_wall_inviscid_flux<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    slopes: Option<Res<MusclSlopes>>,
    wall_vel: Option<Res<SolidWallVelocity>>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let slopes_slice = slopes
        .as_deref()
        .map(|s| s.0.as_slice())
        .filter(|s| !s.is_empty());
    let velocity_bc = wall_vel
        .as_deref()
        .copied()
        .unwrap_or(SolidWallVelocity::NoSlip);

    mesh.for_each_face(&mut |f| {
        if f.patch.is_some() {
            return;
        }
        let owner_solid = mask.solid[f.owner];
        let other_solid = mask.solid[f.other];
        if owner_solid == other_solid {
            return;
        }
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];

        let (u_l, u_r) = if let Some(sl) = slopes_slice {
            let ul = reconstruct_to_face(
                state.u[f.owner],
                &sl[f.owner],
                f.centroid,
                mesh.cell_centroid(f.owner),
            );
            let ur = if mesh.is_local_cell(f.other) {
                reconstruct_to_face(
                    state.u[f.other],
                    &sl[f.other],
                    f.centroid,
                    mesh.cell_centroid(f.other),
                )
            } else {
                state.u[f.other]
            };
            (ul, ur)
        } else {
            (state.u[f.owner], state.u[f.other])
        };

        let fn_old = flux.flux_normal(&u_l, &u_r, eos, nhat);

        if !owner_solid {
            // Fluid is `owner`, solid is `other`; `nhat` points fluid -> solid.
            let u_f = state.u[f.owner];
            let fn_wall = impermeable_wall_inviscid_flux(&u_f, eos, nhat, velocity_bc);
            state.rhs[f.owner] += (fn_old - fn_wall) * (area / mesh.cell_volume(f.owner));
        } else if mesh.is_local_cell(f.other) {
            // Solid is `owner`, fluid is `other`; `-nhat` points fluid -> solid.
            let u_f = state.u[f.other];
            let nhat_into_solid = [-nhat[0], -nhat[1], -nhat[2]];
            let fn_into_solid =
                impermeable_wall_inviscid_flux(&u_f, eos, nhat_into_solid, velocity_bc);
            let fn_wall = ConsVar::new(
                -fn_into_solid.rho,
                -fn_into_solid.rho_u,
                -fn_into_solid.rho_v,
                -fn_into_solid.rho_w,
                -fn_into_solid.rho_e,
            );
            state.rhs[f.other] -= (fn_old - fn_wall) * (area / mesh.cell_volume(f.other));
        }
    });
}

/// Mesh-generic plugin that registers [`correct_solid_wall_inviscid_flux`] in
/// [`MeshScheduleSet::PostFlux`] for any [`FvMesh`] `M`.
///
/// Pair with [`crate::GhostCellIbmPluginFor`], [`crate::IsothermalGhostCellIbmPlugin`],
/// [`crate::ThermalFieldGhostCellIbmPlugin`], or
/// [`crate::FieldValuedBlowingIbmPlugin`] whenever isothermal/CHT wall
/// temperature differences across immersed fluid–solid faces require exact
/// zero inviscid wall mass and energy flux.
pub struct SolidWallInviscidFluxPluginFor<M: FvMesh> {
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: FvMesh> Default for SolidWallInviscidFluxPluginFor<M> {
    fn default() -> Self {
        Self::new()
    }
}

impl<M: FvMesh> SolidWallInviscidFluxPluginFor<M> {
    /// Construct the impermeable fluid–solid wall inviscid flux plugin for mesh `M`.
    pub const fn new() -> Self {
        Self {
            _marker: std::marker::PhantomData,
        }
    }
}

impl<M: FvMesh> Plugin for SolidWallInviscidFluxPluginFor<M> {
    fn build(&self, app: &mut App) {
        app.add_update_system(
            correct_solid_wall_inviscid_flux::<M>,
            MeshScheduleSet::PostFlux,
        );
    }

    fn provides(&self) -> Vec<&str> {
        vec!["ibm_solid_wall_inviscid_flux"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "ibm_ghost_cell"]
    }
}

/// [`UniformMesh`] specialization of [`SolidWallInviscidFluxPluginFor`].
pub struct SolidWallInviscidFluxPlugin;

impl Plugin for SolidWallInviscidFluxPlugin {
    fn build(&self, app: &mut App) {
        SolidWallInviscidFluxPluginFor::<UniformMesh>::new().build(app);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["ibm_solid_wall_inviscid_flux"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "ibm_ghost_cell"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::GhostCellIbmPlugin;
    use field_efvm_eos::IdealGas;
    use field_efvm_solver::{CfdStatePlugin, FluxPlugin, IdealGasPlugin, MusclPlugin};
    use field_efvm_state::PrimVar;
    use field_core::{FieldDefaultPlugins, StructuredMesh, UniformMeshConfig};

    /// Reference 1-D Rankine–Hugoniot normal-shock reflection pressure computed
    /// via the shock Mach number `M_s` solving `2/(gamma+1)*(M_s - 1/M_s) = u_n_in / c`.
    fn rh_shock_wall_pressure_ref(rho: f64, p: f64, c: f64, u_n_in: f64, gamma: f64) -> f64 {
        let a = 0.25 * (gamma + 1.0) * (u_n_in / c);
        let ms = a + (a * a + 1.0).sqrt();
        // Verify the Rankine–Hugoniot velocity jump relation directly.
        let jump = (2.0 / (gamma + 1.0)) * (ms - 1.0 / ms);
        assert!(
            (jump - u_n_in / c).abs() < 1e-12 * (1.0 + u_n_in / c),
            "M_s did not satisfy Rankine–Hugoniot jump"
        );
        p + rho * c * c * (2.0 / (gamma + 1.0)) * (ms * ms - 1.0)
    }

    #[test]
    fn exact_wall_pressure_rest_compression_and_rarefaction() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let rho: f64 = 1.2;
        let p: f64 = 101_325.0;
        for gamma in [1.2_f64, 1.4, 5.0 / 3.0] {
            let c = (gamma * p / rho).sqrt();

            // 1. Rest state: u_n_in = 0 => p_w == p.
            let p_rest = exact_wall_pressure(rho, p, c, 0.0, gamma);
            assert!(
                (p_rest - p).abs() < 1e-12 * p,
                "rest pressure mismatch for gamma={gamma}: {p_rest} vs {p}"
            );

            // 2. Compression (weak acoustic, transonic, hypersonic): exact R-H match.
            for mach in [1e-4_f64, 0.25, 1.0, 3.0, 8.0] {
                let u_in = mach * c;
                let p_w = exact_wall_pressure(rho, p, c, u_in, gamma);
                let p_ref = rh_shock_wall_pressure_ref(rho, p, c, u_in, gamma);
                let rel = (p_w - p_ref).abs() / p_ref;
                assert!(
                    rel < 1e-12,
                    "R-H mismatch at gamma={gamma}, M={mach}: got {p_w}, ref {p_ref} (rel={rel})"
                );
            }

            // Linear acoustic limit: p_w ≈ p + rho * c * u_in for small |u_in|/c.
            let u_small = 1e-5 * c;
            let p_lin_plus = exact_wall_pressure(rho, p, c, u_small, gamma);
            let p_lin_minus = exact_wall_pressure(rho, p, c, -u_small, gamma);
            let dp_plus = (p_lin_plus - p) / (rho * c * u_small);
            let dp_minus = (p - p_lin_minus) / (rho * c * u_small);
            assert!(
                (dp_plus - 1.0).abs() < 1e-4,
                "right acoustic slope mismatch: {dp_plus}"
            );
            assert!(
                (dp_minus - 1.0).abs() < 1e-4,
                "left acoustic slope mismatch: {dp_minus}"
            );

            // 3. Moderate expansion away from wall: exact 1-D isentropic rarefaction.
            for mach in [-0.1_f64, -0.5, -1.5] {
                let u_in = mach * c;
                let base = 1.0 + 0.5 * (gamma - 1.0) * mach;
                assert!(base > RAREFACTION_BASE_FLOOR);
                let p_ref = p * base.powf(2.0 * gamma / (gamma - 1.0));
                let p_w = exact_wall_pressure(rho, p, c, u_in, gamma);
                let rel = (p_w - p_ref).abs() / p_ref;
                assert!(
                    rel < 1e-12,
                    "rarefaction mismatch at gamma={gamma}, M={mach}: got {p_w}, ref {p_ref}"
                );
            }
        }
    }

    #[test]
    fn exact_wall_pressure_positivity_preservation() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let rho: f64 = 0.05;
        let p: f64 = 500.0;
        let gamma: f64 = 1.4;
        let c = (gamma * p / rho).sqrt();

        // Extreme supersonic expansions far past the 1-D vacuum limit (-2/(gamma-1) = -5).
        for mach in [-4.9_f64, -5.0, -6.0, -25.0, -100.0] {
            let p_w = exact_wall_pressure(rho, p, c, mach * c, gamma);
            assert!(
                p_w > 0.0 && p_w.is_finite(),
                "non-positive or non-finite p_w={p_w} at M={mach}"
            );
            let expected_floor = p * RAREFACTION_BASE_FLOOR.powf(2.0 * gamma / (gamma - 1.0));
            assert!(
                p_w >= expected_floor * (1.0 - 1e-12),
                "p_w={p_w} dropped below positivity floor {expected_floor} at M={mach}"
            );
        }

        // Degenerate / floored inputs must still return finite, strictly positive pressure.
        for (r, pr, cs, un, g) in [
            (0.0, 0.0, 0.0, 0.0, 1.4),
            (-1.0, -10.0, -5.0, -1000.0, 1.4),
            (1.0, 100.0, 300.0, -5000.0, 1.0),
            (1.0, 100.0, 300.0, 5000.0, 1.0),
        ] {
            let p_w = exact_wall_pressure(r, pr, cs, un, g);
            assert!(
                p_w > 0.0 && p_w.is_finite(),
                "degenerate input ({r},{pr},{cs},{un},{g}) gave p_w={p_w}"
            );
        }
    }

    #[test]
    fn impermeable_wall_inviscid_flux_zero_mass_and_energy_flux() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let prim = PrimVar {
            rho: 0.4,
            u: 250.0,
            v: -180.0,
            w: 60.0,
            p: 45_000.0,
            t: 45_000.0 / (0.4 * eos.r_gas()),
        };
        let u_f = eos.prim_to_cons(&prim);
        let c = eos.sound_speed(&u_f);
        let nhat = [0.6, -0.8, 0.0];
        let u_n_in = prim.u * nhat[0] + prim.v * nhat[1] + prim.w * nhat[2];
        let p_w = exact_wall_pressure(prim.rho, prim.p, c, u_n_in, eos.gamma_state(&u_f));

        // Slip wall: zero mass, zero energy, purely normal momentum = p_w * nhat.
        let f_slip = impermeable_wall_inviscid_flux(&u_f, &eos, nhat, SolidWallVelocity::Slip);
        assert_eq!(f_slip.rho, 0.0);
        assert_eq!(f_slip.rho_e, 0.0);
        assert!((f_slip.rho_u - p_w * nhat[0]).abs() < 1e-10 * p_w);
        assert!((f_slip.rho_v - p_w * nhat[1]).abs() < 1e-10 * p_w);
        assert!((f_slip.rho_w - p_w * nhat[2]).abs() < 1e-10 * p_w);

        // No-slip wall: zero mass, zero energy, normal momentum = p_w, tangential damping > 0.
        let f_noslip = impermeable_wall_inviscid_flux(&u_f, &eos, nhat, SolidWallVelocity::NoSlip);
        assert_eq!(f_noslip.rho, 0.0);
        assert_eq!(f_noslip.rho_e, 0.0);
        let fn_normal =
            f_noslip.rho_u * nhat[0] + f_noslip.rho_v * nhat[1] + f_noslip.rho_w * nhat[2];
        assert!(
            (fn_normal - p_w).abs() < 1e-10 * p_w,
            "normal momentum mismatch: {fn_normal} vs {p_w}"
        );
        let ut = [
            prim.u - u_n_in * nhat[0],
            prim.v - u_n_in * nhat[1],
            prim.w - u_n_in * nhat[2],
        ];
        let f_tan = [
            f_noslip.rho_u - p_w * nhat[0],
            f_noslip.rho_v - p_w * nhat[1],
            f_noslip.rho_w - p_w * nhat[2],
        ];
        // Tangential flux must align with +u_t (so -f_tan damps fluid tangential velocity).
        let dot = f_tan[0] * ut[0] + f_tan[1] * ut[1] + f_tan[2] * ut[2];
        let expected_dot =
            (u_n_in.abs() + c) * prim.rho * (ut[0] * ut[0] + ut[1] * ut[1] + ut[2] * ut[2]);
        assert!(
            (dot - expected_dot).abs() < 1e-10 * expected_dot,
            "tangential damping mismatch: {dot} vs {expected_dot}"
        );
    }

    /// Builds a 1-D-in-x UniformMesh (6 x 1 x 1 interior cells) with cells i = 2, 3
    /// marked solid (so cell i = 1 has a fluid->solid face on +x and cell i = 4 has
    /// a solid->fluid face on -x), with a 10x isothermal density jump in the solid
    /// ghost cells (`T_fluid = 3000 K`, `T_ghost = 300 K`).
    fn build_isothermal_wall_app(with_muscl: bool, with_correction: bool) -> App {
        let eos = IdealGas::air();
        let p_ref = 20_000.0;
        let t_fluid = 3000.0;
        let t_ghost = 300.0;
        let rho_fluid = p_ref / (eos.r_gas() * t_fluid);
        let rho_ghost = p_ref / (eos.r_gas() * t_ghost); // 10x jump!

        let u_fluid = eos.prim_to_cons(&PrimVar {
            rho: rho_fluid,
            u: 0.0,
            v: 0.0,
            w: 0.0,
            p: p_ref,
            t: t_fluid,
        });
        let u_ghost = eos.prim_to_cons(&PrimVar {
            rho: rho_ghost,
            u: 0.0,
            v: 0.0,
            w: 0.0,
            p: p_ref,
            t: t_ghost,
        });

        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 1,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.06, 0.01, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(CfdStatePlugin::new(move |_| u_fluid))
            .add_plugins(IdealGasPlugin)
            .add_plugins(GhostCellIbmPlugin);
        if with_muscl {
            app.add_plugins(MusclPlugin::<UniformMesh>::rusanov());
        } else {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        if with_correction {
            app.add_plugins(SolidWallInviscidFluxPlugin);
        }
        app.prepare();

        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
            state.u.fill(u_fluid);
            state.rhs.fill(ConsVar::ZERO);
            for i in [2usize, 3usize] {
                let c = mesh.idx(i, 0, 0);
                mask.solid[c] = true;
                state.u[c] = u_ghost;
            }
        }

        app
    }

    #[test]
    fn correct_solid_wall_inviscid_flux_cancels_isothermal_mass_leak_first_and_second_order() {
        let _mpi = cfd_test_harness::serialize_mpi();
        for with_muscl in [false, true] {
            // 1. Without correction: the 10x isothermal density jump produces a large
            //    spurious Rusanov mass and energy leak across both fluid-solid faces.
            let mut app_raw = build_isothermal_wall_app(with_muscl, false);
            app_raw.run();
            {
                let mesh = app_raw.get_resource_ref::<UniformMesh>().unwrap();
                let c_left_fluid = mesh.idx(1, 0, 0);
                let c_right_fluid = mesh.idx(4, 0, 0);
                let reg = app_raw.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.expect::<CfdState>("CfdState");
                assert!(
                    state.rhs[c_left_fluid].rho.abs() > 1.0,
                    "expected large raw Rusanov mass leak at left wall (with_muscl={with_muscl}), got {}",
                    state.rhs[c_left_fluid].rho
                );
                assert!(
                    state.rhs[c_right_fluid].rho.abs() > 1.0,
                    "expected large raw Rusanov mass leak at right wall (with_muscl={with_muscl}), got {}",
                    state.rhs[c_right_fluid].rho
                );
            }

            // 2. With SolidWallInviscidFluxPlugin: exact cancellation of the spurious
            //    mass and inviscid energy flux for both face orientations.
            let mut app_corr = build_isothermal_wall_app(with_muscl, true);
            app_corr.run();
            let mesh = app_corr.get_resource_ref::<UniformMesh>().unwrap();
            let c_left_fluid = mesh.idx(1, 0, 0);
            let c_right_fluid = mesh.idx(4, 0, 0);
            let reg = app_corr.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            for (label, c) in [
                ("left (owner=fluid)", c_left_fluid),
                ("right (other=fluid)", c_right_fluid),
            ] {
                assert!(
                    state.rhs[c].rho.abs() < 1e-10,
                    "{label} wall mass residual not cancelled (with_muscl={with_muscl}): {}",
                    state.rhs[c].rho
                );
                assert!(
                    state.rhs[c].rho_e.abs() < 1e-6,
                    "{label} wall inviscid energy residual not cancelled (with_muscl={with_muscl}): {}",
                    state.rhs[c].rho_e
                );
                // Fluid is at rest at uniform pressure p_ref => net momentum RHS must vanish.
                assert!(
                    state.rhs[c].rho_u.abs() < 1e-8,
                    "{label} rest-state momentum residual non-zero (with_muscl={with_muscl}): {}",
                    state.rhs[c].rho_u
                );
            }
        }
    }

    #[test]
    fn correct_solid_wall_inviscid_flux_preserves_positivity_in_strong_expansion() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let mut app = build_isothermal_wall_app(false, true);

        // Impose strong supersonic flow AWAY from both solid faces:
        // - left fluid cell (i = 1) moves in -x (away from solid at i = 2)
        // - right fluid cell (i = 4) moves in +x (away from solid at i = 3)
        let p_ref = 10_000.0;
        let t_fluid = 1000.0;
        let rho_fluid = p_ref / (eos.r_gas() * t_fluid);
        let c = (eos.gamma * p_ref / rho_fluid).sqrt();
        let u_away = 6.0 * c; // M = 6 expansion away from wall (past vacuum limit)

        let (c_left_fluid, c_right_fluid) = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let cl = mesh.idx(1, 0, 0);
            let cr = mesh.idx(4, 0, 0);
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            state.u[cl] = eos.prim_to_cons(&PrimVar {
                rho: rho_fluid,
                u: -u_away,
                v: 0.0,
                w: 0.0,
                p: p_ref,
                t: t_fluid,
            });
            state.u[cr] = eos.prim_to_cons(&PrimVar {
                rho: rho_fluid,
                u: u_away,
                v: 0.0,
                w: 0.0,
                p: p_ref,
                t: t_fluid,
            });
            (cl, cr)
        };

        app.run();

        // Take a CFL-safe forward Euler step on the two wall-adjacent fluid cells
        // and verify rho, p, T remain strictly positive and finite.
        let dt = 0.2 * 0.01 / (u_away + c);
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        for (label, c_idx) in [("left", c_left_fluid), ("right", c_right_fluid)] {
            let u_next = state.u[c_idx] + state.rhs[c_idx] * dt;
            let prim_next = eos.cons_to_prim(&u_next);
            assert!(
                prim_next.rho > 0.0 && prim_next.rho.is_finite(),
                "{label} density non-positive after strong expansion: {}",
                prim_next.rho
            );
            assert!(
                prim_next.p > 0.0 && prim_next.p.is_finite(),
                "{label} pressure non-positive after strong expansion: {}",
                prim_next.p
            );
            assert!(
                prim_next.t > 0.0 && prim_next.t.is_finite(),
                "{label} temperature non-positive after strong expansion: {}",
                prim_next.t
            );
        }
    }
}
