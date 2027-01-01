//! The CFD half of the r–z formulation: the **hoop-pressure source term** and an
//! axisymmetric CFL.
//!
//! # Where `p/r` comes from
//!
//! The axisymmetric Euler equations are *not* the 2-D Cartesian equations with
//! different volumes. Writing the radial momentum equation out,
//!
//! ```text
//! ∂(ρu_r)/∂t + (1/r) ∂(r ρu_r²)/∂r + ∂(ρu_r u_z)/∂z + ∂p/∂r = 0
//! ```
//!
//! whereas a finite-volume assembly over cylindrical faces and volumes computes
//! the full cylindrical divergence of the flux, including the pressure:
//!
//! ```text
//! (1/r) ∂(r (ρu_r² + p))/∂r = (1/r) ∂(r ρu_r²)/∂r + ∂p/∂r + p/r
//! ```
//!
//! The two differ by exactly `p/r`, so the divergence form over-predicts the
//! inward force by `p/r` per unit volume and the correct equation is recovered by
//! adding `S_r = +p/r` back. Physically it is the net radial component of the
//! pressure acting on the two azimuthal faces that the axisymmetric reduction
//! integrated out — the *hoop* term. (See e.g. Anderson, *Modern Compressible
//! Flow*, 3rd ed., §6.3 for the conical form of the equations, or Toro,
//! *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., §17.1,
//! which presents cylindrical and spherical symmetry as exactly this geometric
//! source term added to the 1-D Cartesian system.)
//!
//! # Why `r_centroid` and not something cleverer
//!
//! With `V_c = 2π r_c ΔA` (exact — see [`crate::mesh`]) the discrete source
//! `(p/r_c)·V_c = 2π p ΔA` is **independent of `r_c`**, and `2π p ΔA` is exactly
//! what the discrete face sum leaves over for a uniform pressure field at *any*
//! radius, including the cell that touches the axis, where the inner face area is
//! identically zero. So the pairing "exact `2π r̄` metrics + `p/r_c` source"
//! cancels to round-off cell by cell. Any other quadrature of `∫ p/r dV` would
//! leave an `O(Δr)` residual on the axis row, which is the classic axisymmetric
//! free-stream failure. Gate 1 of `examples/bench_axisymmetric` measures this.
//!
//! # No swirl
//!
//! `ρu_θ` (the `rho_w` slot) carries no source here. An axisymmetric flow *with*
//! swirl has two further terms (`−ρ u_r u_θ / r` on `ρu_θ` and `+ρ u_θ²/r` on
//! `ρu_r`), which this formulation does **not** add. A run that starts with
//! `u_θ = 0` keeps it zero (the azimuthal faces have zero area and the axis BC
//! reflects `ρu_θ`), so the omission is not silently wrong — but a swirling case
//! would be, and [`hoop_pressure_system`] asserts against it in debug builds.

use field_efvm_eos::{Eos, EosResource, Prandtl, TransportModel, Viscosity};
use field_efvm_solver::{
    diffusive_lambda, diffusive_lambda_turbulent, directional_cell_sizes, first_unusable,
    AxisymAxes, CflScan, SolverConfig, SolverState,
};
use field_efvm_state::{CfdState, EddyViscosity, SolidMask, TurbulentPrandtl};
use field_core::FieldRegistry;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

use crate::mesh::AxisymmetricMetrics;

/// Switch for the hoop-pressure source, so a benchmark can run the *same* r–z
/// discretisation with the term removed and show what it is worth. Defaults to
/// enabled; `false` makes the run a deliberately wrong control, not a
/// configuration anyone should use for physics.
#[derive(Clone, Copy, Debug)]
pub struct HoopSourceEnabled(pub bool);

impl Default for HoopSourceEnabled {
    fn default() -> Self {
        Self(true)
    }
}

/// `Flux`: add the hoop-pressure source `+p/r` to the radial momentum RHS of
/// every owned cell.
///
/// Order-independent within the `Flux` phase: it only *adds* to the accumulator
/// that `zero_rhs_system` cleared in `PreFlux`, so it may run before or after the
/// inviscid sweep.
pub fn hoop_pressure_system<M: AxisymmetricMetrics>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    enabled: Res<HoopSourceEnabled>,
) {
    if !enabled.0 {
        return;
    }
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = state.u[c];
        if !(u.rho > 0.0) {
            continue;
        }
        debug_assert!(
            u.rho_w.abs() <= 1e-10 * u.rho.max(1.0),
            "field_efvm_axisym carries no swirl source terms, but cell {c} has rho_w = {}",
            u.rho_w,
        );
        let r = mesh.cell_radius(c);
        debug_assert!(r > 0.0, "owned cell {c} has non-positive radius {r}");
        state.rhs[c].rho_v += eos.pressure(&u) / r;
    }
}

/// Transport of the viscous part of [`cfl_axisym_system`], `None` in an inviscid run.
/// [`axisym_transport_system`] sets it.
#[derive(Clone, Copy, Debug, Default)]
pub struct AxisymCflTransport(pub Option<TransportModel>);

/// `Setup`, before [`cfl_axisym_system`]: choose the transport that `axisym_viscous_system`
/// uses, `Res<TransportModel>` if registered and otherwise [`Viscosity`] with [`Prandtl`].
///
/// A system of its own because a system has at most ten parameters.
pub fn axisym_transport_system(
    axes: Option<Res<AxisymAxes>>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    prandtl: Option<Res<Prandtl>>,
    mut chosen: ResMut<AxisymCflTransport>,
) {
    chosen.0 = axes.and_then(|_| {
        transport.as_deref().copied().or_else(|| {
            let pr = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
            visc.as_deref().map(|v| TransportModel::from_resources(*v, pr))
        })
    });
}

/// `Setup`: a CFL-limited timestep built from **face areas and cell volumes**
/// rather than from per-axis spacings.
///
/// [`field_efvm_solver::cfl_system`] forms `Σ_axes (|u_axis| + a)/Δ_axis`, which assumes
/// the mesh axes are orthogonal and that `Δ` is a physical distance. Neither
/// holds for a sheared r–z grid, and neither accounts for the azimuthal axis
/// having been integrated out (it would contribute a spurious `(|u_θ| + a)/Δz`).
/// The equivalent mesh-agnostic estimate is
///
/// ```text
/// λ_c = ½ · Σ_{faces of c} (|u·n̂| + a) · A_f / V_c
/// ```
///
/// The `½` makes this agree with the per-axis form on an orthogonal grid, where
/// each axis contributes two faces of equal area: `½·2·(|u_x|+a)·ΔyΔz/V =
/// (|u_x|+a)/Δx`. On the axis row the inner face has `A_f = 0` and `V_c` is
/// halved relative to `2π r_hi ΔA`, and the two effects cancel to give the same
/// `(|u_r| + a)/Δr` — so the axis row does not drive `dt` to zero.
///
/// With an axisymmetric viscous operator the diffusive rate is added, with the transport
/// that [`axisym_transport_system`] chose.
///
/// # Panics
/// If an owned fluid cell has a non-finite or non-positive state, unless
/// [`record_unusable_states`](field_efvm_solver::record_unusable_states) was called.
#[allow(clippy::too_many_arguments)]
pub fn cfl_axisym_system<M: AxisymmetricMetrics>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    transport: Res<AxisymCflTransport>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != field_efvm_solver::RkStage::First {
        return; // dt is held constant across a step's substages
    }
    if let Some(dt) = config.fixed_dt {
        let eos: &dyn Eos = &*eos.0;
        sstate.set_fixed_step(dt, eos, &*comm.0, || {
            let state = reg.expect::<CfdState>("CfdState not registered");
            let mask = reg.get::<SolidMask>();
            let owned = |&c: &usize| mesh.is_local_cell(c) && mesh.cell_volume(c) > 0.0;
            let cells = (0..mesh.n_cells_total()).filter(owned);
            first_unusable(cells, &*mesh, &state.u, mask.as_deref(), eos)
        });
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let eddy = reg.get::<EddyViscosity>();
    let prt = pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR);
    let viscous = transport.0.map(|model| (model, directional_cell_sizes(&*mesh)));

    let n = mesh.n_cells_total();
    let mut acc = vec![0.0f64; n];
    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        // Use the owner's state on both sides: the face speed estimate only needs
        // a local wave speed, and this keeps the pass independent of ghost fill
        // order. (The owner of a physical-boundary face is always interior.)
        let u = &state.u[f.owner];
        if !(u.rho > 0.0) {
            return;
        }
        let vel = u.velocity();
        let un = vel[0] * nhat[0] + vel[1] * nhat[1] + vel[2] * nhat[2];
        let s = (un.abs() + eos.sound_speed(u)) * area;
        acc[f.owner] += s;
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            // The neighbour's own wave speed across the same face.
            let un2 = {
                let v2 = state.u[f.other].velocity();
                v2[0] * nhat[0] + v2[1] * nhat[1] + v2[2] * nhat[2]
            };
            if state.u[f.other].rho > 0.0 {
                acc[f.other] +=
                    (un2.abs() + eos.sound_speed(&state.u[f.other])) * area;
            }
        }
    });

    let mask = reg.get::<SolidMask>();
    let mut scan = CflScan::default();
    for (c, &sum) in acc.iter().enumerate() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let v = mesh.cell_volume(c);
        if v > 0.0 {
            let u = &state.u[c];
            let a = eos.sound_speed(u);
            let mut lambda = 0.5 * sum / v;
            if let Some((model, hc_all)) = &viscous {
                if a > 0.0 {
                    let t = eos.cons_to_prim(u).t;
                    let mu = model.mu(t);
                    let gamma = eos.gamma_state(u);
                    if let Some(ev) = eddy.as_deref() {
                        lambda += diffusive_lambda_turbulent(
                            mu,
                            ev.mu_t[c],
                            u.rho,
                            gamma,
                            model.prandtl,
                            prt,
                            hc_all[c],
                        );
                    } else {
                        lambda += diffusive_lambda(mu, u.rho, gamma, model.prandtl, hc_all[c]);
                    }
                }
            }
            let solid = mask.as_ref().is_some_and(|m| m.solid[c]);
            scan.add(u, a, lambda, solid, || mesh.cell_centroid(c));
        }
    }
    scan.set_time_step(config.cfl, eos, &*comm.0, &mut sstate);
}
