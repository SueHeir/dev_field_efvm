//! The solver heart: RHS assembly over `FvMesh` faces, time integration, CFL
//! timestep, and the GRASS plugins that wire them into [`MeshScheduleSet`].
//!
//! This is the dev_field_efvm analog of DIRT's `dirt_granular` — the crate that owns
//! the per-step compute loop. It writes **no** mesh, storage, or halo code: it
//! reads the registered [`CfdState`], iterates the substrate's faces, and lets
//! `field_core` move ghosts. The inviscid flux loop is generic over any
//! [`FvMesh`], and so is the CFL estimate: [`inviscid_lambda`] is the single
//! signal-speed formula, evaluated from per-axis spacing by [`cfl_system`] and
//! from face geometry by [`cfl_generic_system`]. Only the *viscous* CFL term
//! still needs [`StructuredMesh`].

use std::borrow::Borrow;
use std::marker::PhantomData;
use std::sync::Arc;

use field_efvm_eos::{
    gas_difference, thermal_conductivity_cp, Eos, EosResource, EquilibriumAir, IdealGas,
    Prandtl, ThermallyPerfectGas, TransportModel, Viscosity,
};
use field_efvm_riemann::{FluxScheme, RiemannFlux};
use field_efvm_state::{
    CfdState, ConsVar, EddyViscosity, InflowMisfits, PrimVar, SolidMask, SolidWallThermal,
    TurbulentPrandtl, TurbulentTransport, WallFaceTemperatures,
};
use field_core::{
    halo_exchange_forward_all, CartesianMesh, Face, FieldRegistry, FvMesh, MeshScheduleSet,
    StructuredMesh, Vec3,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Local, Res, ResMut};

mod integrate;
pub use integrate::{
    EulerIntegrator, Rk3Integrator, RkStage, SubstepResult, TimeIntegrator, TimeIntegratorResource,
};

pub mod positivity;
pub mod sponge;
pub use sponge::{outlet_sponge_system, OutletSponge, SpongeCfg, SpongeTarget};
pub use positivity::{
    admissible_theta, backtracking_slope_scale, cons_admissible, face_state_is_positive,
    positivity_tripwire_system, reported_velocity, scan_positivity, slope_positivity_guard_system,
    PositivityClip, PositivityScan, PositivityTripwire, PositivityTripwirePlugin, SlopeGuardStats,
    Violation,
};

pub mod reconstruct;
pub use reconstruct::{
    compute_recon_slopes_system, face_states_from_stencil, recon_flux_system,
    reconstruct_face_state, scan_face_positivity, slopes_from_stencil, FaceViolation, ReconScratch,
    ReconstructVars, ReconstructionConfig, Slope, Stencil,
};

mod cfl_scan;
pub use cfl_scan::{
    first_unusable, nan_if_unusable, record_unusable_states, unusable_state, CflScan,
    OnUnusableState, UnusableState,
};

mod split;
pub use split::SplitSides;

pub mod shock_aligned;
pub use shock_aligned::{
    shock_sensor_system, ShockAlignedDissipation, ShockAlignedDissipationPlugin,
};

mod seam;
pub use seam::{seam_gradient_system, SeamGradients};

mod time_target;
pub use time_target::{
    advance_to_time_target, advance_to_time_target_with, substeps_per_step, time_target_reached,
    time_target_system, TimeTarget, TimeTargetPlugin,
};

pub mod diagnostics;
pub use diagnostics::{
    count_cells_beyond, max_rel_drift, owned_cells, rho_stats, total_mass, totals, RhoStats,
};

pub mod axisym_viscous;
pub use axisym_viscous::{
    assemble_axisym_viscous, assemble_axisym_viscous_with_workspace,
    assemble_axisym_viscous_with_workspace_turb, axisym_axial_face_flux, axisym_cell_contribution,
    axisym_hoop_source, axisym_neighbour_thermal, axisym_radial_face_flux, axisym_viscous_system,
    axisym_viscous_transport_system,
    populate_axisym_workspace, populate_axisym_workspace_turb, AxisymAxes, AxisymCellContribution,
    AxisymCellSample, AxisymFaceFlux, AxisymViscousPlugin, AxisymViscousWorkspace,
};

pub mod viscous_soa;
pub use viscous_soa::{assemble_viscous_soa, assemble_viscous_soa_eos, ViscousScratch};

pub mod wall_coupling;
pub use wall_coupling::{
    fluid_state_rel_change, QuasiSteadyConfig, QuasiSteadyEpochReport, QuasiSteadyStopReason,
    QuasiSteadyWallDriver,
};

// ─── Resources ───────────────────────────────────────────────────────────────
// `EosResource` lives in `field_efvm_eos` (shared with `field_efvm_boundary`).

/// The active numerical flux scheme.
pub struct RiemannFluxResource(pub Arc<dyn RiemannFlux>);

/// Initial-condition closure: maps a cell centroid to its conserved state.
pub struct InitState(pub Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>);

/// Static solver settings. Deserializable from a `[solver]` config section.
///
/// Every field here is read by [`SolverPlugin`] (or [`CfdCorePlugin`]) — that is
/// the contract, and `deny_unknown_fields` is what keeps it true from the config
/// side: a `[solver]` key this struct does not have is a hard error, not a
/// silently ignored request.
///
/// **Reconstruction order is not a field here, deliberately.** Spatial order is
/// selected by *which flux plugin* you add — [`FluxPlugin`] / [`FastFluxPlugin`]
/// for the 1st-order piecewise-constant sweep, [`MusclPlugin`] for 2nd-order
/// MUSCL — because that choice also carries the Riemann solver and the slope
/// limiter, which a `bool` cannot express, and because exactly one plugin may
/// register a system in `MeshScheduleSet::Flux` (two would both *accumulate*
/// into the same RHS and double the flux divergence). A `muscl: bool` field used
/// to sit here, initialised at 45 call sites across 29 files (counted against
/// main @ 4e1fd11; it was 15 when the goal to delete it was written, and the
/// count grew at every rebase) and set by a `muscl =` key in three example
/// `config.toml`s, and **read nowhere** — so a
/// config-driven run asking for MUSCL silently got 1st order. It is gone rather
/// than wired, and `deny_unknown_fields` means `muscl = true` in a TOML now
/// fails loudly instead of being dropped. See
/// `tests::muscl_is_a_plugin_choice_not_a_config_field`.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SolverConfig {
    /// CFL number (used when `fixed_dt` is `None`). Every fluid cell must then have
    /// positive density and pressure: an exact vacuum is not supported.
    pub cfl: f64,
    /// Override the CFL-computed timestep with a fixed value. The fluid cells are still
    /// checked, every [`SolverState::fixed_check_every`] steps.
    pub fixed_dt: Option<f64>,
    /// Add the viscous (Navier–Stokes) terms. Bounds the solver to a
    /// `StructuredMesh` and tightens the CFL with the viscous spectral radius.
    pub viscous: bool,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self { cfl: 0.4, fixed_dt: None, viscous: false }
    }
}

/// Per-step solver state advanced by the scheduler.
pub struct SolverState {
    pub dt: f64,
    pub time: f64,
    pub step: u64,
    pub rk_stage: RkStage,
    /// What the CFL systems do about an unusable fluid state.
    pub on_unusable: OnUnusableState,
    /// Look for an unusable fluid state every this many steps under
    /// [`SolverConfig::fixed_dt`]; 0 means never.
    pub fixed_check_every: u64,
}

impl Default for SolverState {
    fn default() -> Self {
        Self {
            dt: 0.0,
            time: 0.0,
            step: 0,
            rk_stage: RkStage::First,
            on_unusable: OnUnusableState::Stop,
            fixed_check_every: 1,
        }
    }
}

/// Whether cells currently advance by their own time steps, so that
/// `SolverState::dt` and `time` are not physical. Absent means they do not.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LocalTimeStepActive(pub bool);

// ─── Systems ─────────────────────────────────────────────────────────────────

/// `Halo`: forward-exchange every registered field (the conserved state, and the
/// solid mask once IBM is registered) across rank boundaries. Serial = no-op.
pub fn halo_system<M: FvMesh>(mesh: Res<M>, reg: Res<FieldRegistry>, comm: Res<CommResource>) {
    halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);
}

/// `PreFlux`: reset the RHS accumulator (`#[zero]` columns) before any flux or
/// viscous system adds to it. Split out of the flux system so the inviscid and
/// viscous contributions can both *accumulate* in `Flux` in any order.
pub fn zero_rhs_system<M: FvMesh>(mesh: Res<M>, reg: Res<FieldRegistry>) {
    reg.zero_all(mesh.n_cells_total());
}

/// `Flux`: assemble inviscid flux divergence over every face. The conservative
/// two-sided scatter: a face's normal flux leaves `owner` and (for an interior
/// face) enters `other`, each scaled by `area / volume`.
pub fn flux_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    shock: Option<Res<ShockAlignedDissipation>>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let shock = shock.as_deref();
    let mask = reg.get::<SolidMask>();
    let mask = mask.as_deref();

    mesh.for_each_face(&mut |f| {
        let u_owner = state.u[f.owner];
        let u_other = state.u[f.other];
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let mut fn_ = flux.flux_normal(&u_owner, &u_other, eos, nhat);
        if let Some(shock) = shock {
            fn_ = shock.apply(fn_, &state.u, eos, nhat, [f.owner, f.other], mask);
        }

        // `owner` is always a local interior cell. Scatter into `other` only when
        // it is an owned cell (an interior face's `other` may be a halo ghost
        // under MPI — the neighbor rank computes that face and owns that cell).
        state.rhs[f.owner] -= fn_ * (area / mesh.cell_volume(f.owner));
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            state.rhs[f.other] += fn_ * (area / mesh.cell_volume(f.other));
        }
    });
}

// ─── MUSCL 2nd-order reconstruction (generic over CartesianMesh) ──────────────

/// Limited slopes Δ of each owned cell in conserved variables, one per axis: the change over
/// one cell width. Recomputed every RK substep by [`compute_slopes_system`].
///
/// A face centre lies half a width from the cell centre on the face's axis. Between a cell and
/// its four finer neighbours, it also lies a quarter of the coarse width to the side on both other
/// axes. The slopes next to such faces use the real distances, so a linear field is reproduced at
/// every face. The second field holds which sides those are.
#[derive(Default)]
pub struct MusclSlopes(pub Vec<[ConsVar; 3]>, pub(crate) SplitSides);

/// Which TVD slope limiter [`compute_slopes_system`] applies to the forward/
/// backward differences. Both are 2nd-order TVD limiters; they differ in how much
/// they clip near extrema, which sets the scheme's *effective* order on smooth
/// flows:
/// - [`Minmod`](SlopeLimiter::Minmod) — the most diffusive TVD limiter: it takes
///   the smaller-magnitude one-sided difference and **zeros the slope at every
///   smooth extremum**, so on a smooth field it degrades the formal 2nd order to
///   ≈1.6 in L1 (the extremum is clipped to piecewise-constant). Most robust near
///   strong shocks.
/// - [`MonotonizedCentral`](SlopeLimiter::MonotonizedCentral) — van Leer's MC
///   limiter: the central difference bounded by twice each one-sided difference.
///   Still TVD, but it only clips where a genuine over/undershoot would occur, so
///   it preserves the reconstruction's **full 2nd-order** accuracy on smooth flows
///   (≈2.0 in L1 on the isentropic vortex — see the order gate).
///
/// Default is [`Minmod`](SlopeLimiter::Minmod), preserving the historical scheme;
/// choose `MonotonizedCentral` when 2nd-order accuracy on smooth flow matters more
/// than maximal shock robustness.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub enum SlopeLimiter {
    #[default]
    Minmod,
    MonotonizedCentral,
}

/// Two-argument minmod: 0 if the one-sided differences disagree in sign, else the
/// smaller-magnitude one. Bounds the slope (keeps the scheme TVD); it does not
/// re-check the reconstructed face value, so it is stable rather than provably
/// monotone.
#[inline]
fn minmod(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() < b.abs() {
        a
    } else {
        b
    }
}

/// Monotonized-central (MC) limiter of the two one-sided differences: the central
/// slope `(a+b)/2` clamped to `±2·min(|a|,|b|)`. Zero when the differences disagree
/// in sign (same TVD guard as minmod), but away from extrema it keeps the full
/// central slope, so it is 2nd-order accurate at smooth extrema where minmod clips.
#[inline]
fn monotonized_central(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else {
        let s = if a > 0.0 { 1.0 } else { -1.0 };
        s * (2.0 * a.abs()).min(2.0 * b.abs()).min(0.5 * (a + b).abs())
    }
}

/// The scalar limiter function behind [`SlopeLimiter`], shared with the
/// generalised reconstruction in [`crate::reconstruct`] so that both paths limit
/// with the *same* function and a limiter change cannot diverge between them.
#[inline]
pub(crate) fn limited_slope_fn(limiter: SlopeLimiter) -> fn(f64, f64) -> f64 {
    match limiter {
        SlopeLimiter::Minmod => minmod,
        SlopeLimiter::MonotonizedCentral => monotonized_central,
    }
}

/// Apply `limiter` to the forward/backward differences of every conserved
/// component. Limiting on *conserved* (not characteristic) variables — the usual
/// robust heuristic — so it is strictly TVD only for scalar advection; on the
/// Euler system it can mildly smear contacts near strong shocks.
#[inline]
fn limited_slope_cons(fwd: ConsVar, bwd: ConsVar, limiter: SlopeLimiter) -> ConsVar {
    let lim = limited_slope_fn(limiter);
    ConsVar::new(
        lim(fwd.rho, bwd.rho),
        lim(fwd.rho_u, bwd.rho_u),
        lim(fwd.rho_v, bwd.rho_v),
        lim(fwd.rho_w, bwd.rho_w),
        lim(fwd.rho_e, bwd.rho_e),
    )
}

/// Mean of the conserved states of the neighbours across one axis face (one
/// for a same/coarser neighbour, four averaged for a finer side). `None` if the
/// neighbour is across a non-local boundary (empty slice ⇒ first order).
#[inline]
fn neighbor_mean(idx: &[usize], u: &[ConsVar]) -> Option<ConsVar> {
    if idx.is_empty() {
        return None;
    }
    let mut s = ConsVar::ZERO;
    for &i in idx {
        s += u[i];
    }
    Some(s * (1.0 / idx.len() as f64))
}

/// `Flux`, before [`muscl_flux_system`] and after every boundary ghost and wall cell is
/// written: limited central-difference slopes per owned cell, in conserved variables. An axis
/// with no neighbour on one side has zero slope. [`muscl_flux_system`] fills the ghost slopes.
pub fn compute_slopes_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    limiter: Res<SlopeLimiter>,
    comm: Res<CommResource>,
    mut slopes: ResMut<MusclSlopes>,
) {
    let limiter = *limiter;
    let state = reg.expect_mut::<CfdState>("CfdState not registered");
    // Size + index the slope buffer by the *full* cell array (locals + ghosts), so
    // it is addressable by any face's `owner`/`other` regardless of how the mesh
    // packs local cells. `ForestMesh` packs locals contiguously at the front
    // (indices < n_local); `UniformMesh` interleaves them with ghost layers in a
    // padded raw array — both are handled by keying on the cell index directly and
    // skipping non-local cells via `is_local_cell`.
    let n = mesh.n_cells_total();
    slopes.0.resize(n, [ConsVar::ZERO; 3]);
    slopes.1.begin(n);

    for c in 0..n {
        if !mesh.is_local_cell(c) {
            slopes.0[c] = [ConsVar::ZERO; 3];
            continue;
        }
        let u_self = state.u[c];
        let mut s = [ConsVar::ZERO; 3];
        for (axis, slot) in s.iter_mut().enumerate() {
            let [neg, pos] = [false, true].map(|hi| {
                let cells = mesh.axis_neighbors(c, axis, hi);
                slopes.1.note(c, axis, hi, cells.len());
                neighbor_mean(cells, &state.u)
            });
            // Missing a neighbour on this axis ⇒ stay 1st-order on this axis only
            // (slot keeps its zero); the other axes are unaffected.
            if let (Some(up), Some(un)) = (pos, neg) {
                *slot = limited_slope_cons(up - u_self, u_self - un, limiter);
            }
        }
        slopes.0[c] = s;
    }

    let MusclSlopes(slopes, split) = &mut *slopes;
    if !split.finish(&*mesh, &*comm.0) {
        return;
    }
    let cons = |i: usize| {
        let u = &state.u[i];
        [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e]
    };
    for (c, slope) in slopes.iter_mut().enumerate() {
        if mesh.is_local_cell(c) && !split.is_regular(c) {
            let limit = limited_slope_fn(limiter);
            let mut s = split.differences(&*mesh, c, cons).map(|d| {
                d.map_or([0.0; 5], |(fwd, bwd)| std::array::from_fn(|k| limit(fwd[k], bwd[k])))
            });
            split.bound(&*mesh, c, cons, &mut s);
            *slope = s.map(|s| ConsVar::new(s[0], s[1], s[2], s[3], s[4]));
        }
    }
}

/// Half a cell along each axis on which `point` lies off the centre `cc`, with its sign.
#[inline]
pub(crate) fn half_cell_offset(point: Vec3, cc: Vec3) -> Vec3 {
    std::array::from_fn(|axis| {
        if point[axis] > cc[axis] {
            0.5
        } else if point[axis] < cc[axis] {
            -0.5
        } else {
            0.0
        }
    })
}

/// A cell's conserved state `offset` cell widths from its centre.
#[inline]
pub(crate) fn reconstruct_at(u_self: ConsVar, slope: &[ConsVar; 3], offset: Vec3) -> ConsVar {
    let mut u = u_self;
    for (sl, frac) in slope.iter().zip(offset) {
        u += *sl * frac;
    }
    u
}

/// Whether `face` joins two gas cells or two wall cells, so that both sides may reconstruct.
#[inline]
pub(crate) fn reconstructs_across(mask: Option<&SolidMask>, face: &Face) -> bool {
    face.patch.is_none() && mask.is_none_or(|m| m.solid[face.owner] == m.solid[face.other])
}

/// The left (`owner`) and right (`other`) states of `face` under MUSCL.
///
/// Physical-boundary faces and the walls of immersed bodies stay first order: the wall
/// cell mirrors the cell-centre state, and reconstructing one side would give the wall a
/// mass flux. `slopes` must hold the ghosts' exchanged slopes (see
/// [`MusclSlopes::exchange`]).
///
/// The two cells must have the same size, because the slopes alone do not tell which one is
/// finer. [`MusclSlopes::face_states`] handles every face.
#[inline]
pub fn muscl_face_states<M: FvMesh>(
    mesh: &M,
    u: &[ConsVar],
    slopes: &[[ConsVar; 3]],
    mask: Option<&SolidMask>,
    face: &Face,
) -> (ConsVar, ConsVar) {
    let (owner, other) = (face.owner, face.other);
    if !reconstructs_across(mask, face) {
        return (u[owner], u[other]);
    }
    let cc = mesh.cell_centroid(other);
    let toward = other_face_point(mesh, face, cc);
    (
        reconstruct_at(
            u[owner],
            &slopes[owner],
            half_cell_offset(face.centroid, mesh.cell_centroid(owner)),
        ),
        reconstruct_at(u[other], &slopes[other], half_cell_offset(toward, cc)),
    )
}

impl MusclSlopes {
    /// [`muscl_face_states`] that also handles a face between a cell and a finer neighbour.
    #[inline]
    pub fn face_states<M: FvMesh>(
        &self,
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        face: &Face,
    ) -> (ConsVar, ConsVar) {
        let (owner, other) = (face.owner, face.other);
        match self.1.face_offsets(mesh, face) {
            Some([at_owner, at_other]) if reconstructs_across(mask, face) => (
                reconstruct_at(u[owner], &self.0[owner], at_owner),
                reconstruct_at(u[other], &self.0[other], at_other),
            ),
            _ => muscl_face_states(mesh, u, &self.0, mask, face),
        }
    }
}

/// The point `face.other`, centred at `cc`, reconstructs toward.
#[inline]
pub(crate) fn other_face_point<M: FvMesh>(mesh: &M, face: &Face, cc: Vec3) -> Vec3 {
    if mesh.is_local_cell(face.other) {
        face.centroid
    } else {
        seam::ghost_face_point(face.centroid, face.area_normal.map(|n| -n), cc)
    }
}

/// `Flux`: the **MUSCL** inviscid sweep, the same two-sided scatter as
/// [`flux_system`] with face states from [`MusclSlopes::face_states`].
///
/// Exchanges the slopes first, after every system that limits them, so both ranks at a seam
/// compute the same flux.
pub fn muscl_flux_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    comm: Res<CommResource>,
    mut slopes: ResMut<MusclSlopes>,
    shock: Option<Res<ShockAlignedDissipation>>,
) {
    slopes.exchange(mesh.halo_plan(), &*comm.0);
    let shock = shock.as_deref();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let slopes = &*slopes;
    let mask = reg.get::<SolidMask>();
    let mask = mask.as_deref();

    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let (u_l, u_r) = slopes.face_states(&*mesh, &state.u, mask, f);
        let mut fn_ = flux.flux_normal(&u_l, &u_r, eos, nhat);
        if let Some(shock) = shock {
            fn_ = shock.apply(fn_, &state.u, eos, nhat, [f.owner, f.other], mask);
        }
        state.rhs[f.owner] -= fn_ * (area / mesh.cell_volume(f.owner));
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            state.rhs[f.other] += fn_ * (area / mesh.cell_volume(f.other));
        }
    });
}

/// Per-substep cache of primitives + sound speeds, so the structured fast path
/// computes them once per cell instead of redundantly per face.
#[derive(Default)]
pub struct SolverScratch {
    pub prim: Vec<PrimVar>,
    pub sound: Vec<f64>,
}

impl SolverScratch {
    fn refresh(&mut self, u: &[ConsVar], eos: &dyn Eos, n: usize) {
        self.prim.resize(n, PrimVar::default());
        self.sound.resize(n, 0.0);
        for (c, uc) in u.iter().enumerate().take(n) {
            if uc.rho > 0.0 {
                self.prim[c] = eos.cons_to_prim(uc);
                self.sound[c] = eos.sound_speed(uc);
            } else {
                self.prim[c] = PrimVar::default();
                self.sound[c] = 0.0;
            }
        }
    }
}

#[inline(always)]
fn cached_flux<F: FluxScheme>(
    scheme: &F,
    u: &[ConsVar],
    s: &SolverScratch,
    l: usize,
    r: usize,
    eos: &dyn Eos,
    dir: usize,
) -> ConsVar {
    scheme.flux_scheme_cached(&u[l], &u[r], &s.prim[l], &s.prim[r], s.sound[l], s.sound[r], eos, dir)
}

/// `Flux`: the **structured fast path** — toy-cfd's fused `(i,j,k)` sweep with a
/// per-substep [`SolverScratch`] and `flux_scheme_cached` (skips the redundant
/// sound-speed sqrts the generic `flux_system` redoes per face). Monomorphized
/// over the concrete flux scheme `F` (so the flux body inlines), and bounded to
/// [`StructuredMesh`]. Produces the same RHS as `flux_system`; the
/// `fast_path_matches_generic` test pins them together.
///
/// Safe on any rank count: a subdomain-edge face reads its ghost whether a
/// boundary condition or the halo filled it, and first-order states need nothing
/// else from the neighbour.
pub fn flux_fast_system<M: StructuredMesh, F: FluxScheme + Send + Sync + 'static>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    scheme: Res<F>,
    mut scratch: ResMut<SolverScratch>,
    shock: Option<Res<ShockAlignedDissipation>>,
) {
    let shock = shock.as_deref();
    let mask = reg.get::<SolidMask>();
    let mask = mask.as_deref();
    let eos: &dyn Eos = &*eos.0;
    let scheme = &*scheme;
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let n = mesh.n_cells_total();
    scratch.refresh(&state.u, eos, n);
    let face_flux = |u: &[ConsVar], scratch: &SolverScratch, l: usize, r: usize, dir: usize| {
        let f = cached_flux(scheme, u, scratch, l, r, eos, dir);
        match shock {
            Some(shock) => {
                let mut nhat = [0.0; 3];
                nhat[dir] = 1.0;
                shock.apply(f, u, eos, nhat, [l, r], mask)
            }
            None => f,
        }
    };

    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    for k in 0..nk {
        let kr = k + ng;
        for j in 0..nj {
            let jr = j + ng;
            for i in 0..ni {
                let ir = i + ng;
                let owner = mesh.idx_raw(ir, jr, kr);
                let vol = mesh.cell_volume(owner);
                let (dx, dy, dz) = (mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k));

                // One positive face per axis, plus the low-boundary face at index 0.
                // Each axis: (dir, face area, +neighbour raw idx, has-interior-neighbour,
                //             at-low-edge, −neighbour raw idx).
                let axes = [
                    (0usize, dy * dz, mesh.idx_raw(ir + 1, jr, kr), i + 1 < ni, i == 0, mesh.idx_raw(ir - 1, jr, kr)),
                    (1, dx * dz, mesh.idx_raw(ir, jr + 1, kr), j + 1 < nj, j == 0, mesh.idx_raw(ir, jr - 1, kr)),
                    (2, dx * dy, mesh.idx_raw(ir, jr, kr + 1), k + 1 < nk, k == 0, mesh.idx_raw(ir, jr, kr - 1)),
                ];
                for (dir, area, hi, hi_interior, at_lo, lo) in axes {
                    let inv = area / vol;
                    // +axis face: F·n̂ = flux(owner, other). Out of owner; into other
                    // only if the neighbour is a local interior cell.
                    let f = face_flux(&state.u, &scratch, owner, hi, dir);
                    state.rhs[owner] -= f * inv;
                    if hi_interior {
                        state.rhs[hi] += f * (area / mesh.cell_volume(hi));
                    }
                    // −axis face at the low edge: outward normal flips, owner sits on
                    // the + side ⇒ contribution is +flux(ghost, owner).
                    if at_lo {
                        let fb = face_flux(&state.u, &scratch, lo, owner, dir);
                        state.rhs[owner] += fb * inv;
                    }
                }
            }
        }
    }
}

// ─── Viscous (Navier–Stokes) operator ────────────────────────────────────────
//
// The operator is assembled in **conservative face-flux form**. For a cell with
// per-axis thickness `Δx_d`,
//
// ```text
//   RHS_i = Σ_d [ τ_{i,d}|_{+} − τ_{i,d}|_{−} ] / Δx_d
//   RHS_E = Σ_d [ G_d|_{+}     − G_d|_{−}     ] / Δx_d ,
//   G_d   = Σ_i τ_{i,d} ū_i − q_d ,   q_d = −k ∂T/∂x_d
// ```
//
// with the stress the full Newtonian one under Stokes' hypothesis,
//
// ```text
//   τ_ij = μ (∂u_i/∂x_j + ∂u_j/∂x_i) − (2/3) μ (∇·u) δ_ij .
// ```
//
// Writing the energy RHS as the divergence of `τ·u − q` is what makes it carry
// **both** halves of `∇·(τ·u) = u·(∇·τ) + τ:∇u`. The pre-2026-12 operator
// carried only `u·(∇·τ) + κ∇²T`, so the shear-work term `Φ = τ:∇u` — every watt
// of viscous heating — was silently discarded and the viscous operator did not
// conserve total energy. Because each face has exactly one flux value, shared by
// the two cells that own it with opposite sign, `Σ_c V_c RHS_c` telescopes to the
// domain-boundary flux: the only net viscous energy source is the rate of work
// the boundaries do (zero for a stationary adiabatic wall).

/// One cell's contribution to a viscous face flux.
///
/// Carries the primitive state the face needs plus the **cell-centred** velocity
/// gradient, because the tangential columns of `∇u` at a face cannot be formed
/// from the two adjacent cells alone.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ViscousCellState {
    /// Velocity `[u, v, w]`.
    pub vel: [f64; 3],
    /// Temperature.
    pub t: f64,
    /// Dynamic viscosity `μ`.
    pub mu: f64,
    /// Thermal conductivity `k`.
    pub kappa: f64,
    /// Cell-centred velocity gradient, `grad[i][j] = ∂u_i/∂x_j`, from central
    /// differences over the cell's six axis neighbours.
    pub grad: [[f64; 3]; 3],
    /// Whether `grad` is populated: true for owned fluid cells, and for halo
    /// ghosts of fluid cells once [`SeamGradients::apply`] has run. A
    /// physical-boundary ghost or a solid cell has none, so its face takes the
    /// tangential gradient from the fluid side alone.
    pub has_grad: bool,
}

/// The viscous flux through one face, oriented along **+axis**.
///
/// The same face is shared by the cell below it and the cell above it; both read
/// this one value, with opposite sign in their flux difference, which is what
/// makes the operator telescope.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ViscousFaceFlux {
    /// `τ_{i,axis}` — the viscous momentum flux, component by component.
    pub stress: [f64; 3],
    /// Fourier heat flux through the face, `q_axis = −k ∂T/∂x_axis`.
    ///
    /// Negative when the temperature *increases* along `+axis`: heat flows from
    /// hot to cold.
    pub heat: f64,
    /// Total viscous energy flux, `Σ_i τ_{i,axis} ū_i − q_axis`.
    pub energy: f64,
}

/// The viscous flux through the face between `lo` (on the low side) and `hi` (on
/// the high side) along `axis`, with `h` the centre-to-centre distance.
///
/// The face velocity gradient takes its **normal** column from the two-point
/// difference across the face — which is where the boundary condition enters, via
/// the ghost state on one side — and its **tangential** columns from the mean of
/// the two cells' centred gradients, or from whichever single side has one (see
/// [`ViscousCellState::has_grad`]).
///
/// Exact by construction on a linear velocity field: the normal difference of a
/// linear field is its exact derivative, the centred tangential differences are
/// exact, and their mean is exact. So uniform translation gives identically zero
/// stress, a rigid rotation gives identically zero stress (`∂u_i/∂x_j` and
/// `∂u_j/∂x_i` cancel), and a linear shear `u = (a y, 0, 0)` gives exactly
/// `τ_xy = μ a`.
pub fn viscous_face_flux(
    axis: usize,
    lo: &ViscousCellState,
    hi: &ViscousCellState,
    h: f64,
) -> ViscousFaceFlux {
    let n = axis;
    let inv_h = 1.0 / h;

    // Face velocity gradient `g[i][j] = ∂u_i/∂x_j`.
    let mut g = [[0.0f64; 3]; 3];
    for (i, g_i) in g.iter_mut().enumerate() {
        for (j, g_ij) in g_i.iter_mut().enumerate() {
            *g_ij = if j == n {
                (hi.vel[i] - lo.vel[i]) * inv_h
            } else {
                match (lo.has_grad, hi.has_grad) {
                    (true, true) => 0.5 * (lo.grad[i][j] + hi.grad[i][j]),
                    (true, false) => lo.grad[i][j],
                    (false, true) => hi.grad[i][j],
                    (false, false) => 0.0,
                }
            };
        }
    }

    let mu_f = 0.5 * (lo.mu + hi.mu);
    let kappa_f = 0.5 * (lo.kappa + hi.kappa);
    let div_u = g[0][0] + g[1][1] + g[2][2];

    let mut stress = [0.0f64; 3];
    for i in 0..3 {
        stress[i] = mu_f * (g[i][n] + g[n][i]);
    }
    stress[n] -= (2.0 / 3.0) * mu_f * div_u;

    let heat = -kappa_f * (hi.t - lo.t) * inv_h;
    let energy = stress[0] * 0.5 * (lo.vel[0] + hi.vel[0])
        + stress[1] * 0.5 * (lo.vel[1] + hi.vel[1])
        + stress[2] * 0.5 * (lo.vel[2] + hi.vel[2])
        - heat;

    ViscousFaceFlux { stress, heat, energy }
}

/// The state a *solid* neighbour contributes to `asker`'s face under the
/// default adiabatic IBM wall: no-slip `u = 0` and adiabatic `T = T_asker` (so
/// the face carries no conductive flux), with no centred gradient of its own.
/// Any other neighbour contributes itself.
#[inline]
pub fn viscous_neighbour(
    asker: &ViscousCellState,
    neighbour: &ViscousCellState,
    neighbour_is_solid: bool,
) -> ViscousCellState {
    viscous_neighbour_thermal(asker, neighbour, neighbour_is_solid, SolidWallThermal::Adiabatic)
}

/// Like [`viscous_neighbour`], parameterized by [`SolidWallThermal`].
///
/// Accepts either an owned [`SolidWallThermal`] or `&SolidWallThermal` via
/// [`Borrow`] so callers holding a [`SolidWallThermal::Field`] never clone its
/// per-cell temperature vector in face loops.
///
/// - [`SolidWallThermal::Adiabatic`]: identical to [`viscous_neighbour`]
///   (`vel = 0`, `t = asker.t`, zero conductive flux).
/// - [`SolidWallThermal::Isothermal`]: keeps `neighbour.vel` (the
///   mirrored no-slip wall velocity written by `field_efvm_ibm`) and synthesizes the
///   viscous ghost temperature `t = 2 * t_wall - asker.t` so the face midpoint
///   satisfies `T_face = t_wall` identically (`(asker.t - t) / h = (asker.t - t_wall) / (h/2)`),
///   even for cold hypersonic walls (`asker.t > 2 * t_wall`) where `state.u[solid]`
///   holds the density-symmetric inviscid reflection (`rho_g = rho_i, T_g = T_i`).
/// - [`SolidWallThermal::Field`]: use [`viscous_neighbour_thermal_at`] when the
///   solid neighbour cell index is known; calling this cell-index-free helper
///   with `Field` reads `neighbour.t` as-is.
/// - [`SolidWallThermal::RadiativeEquilibrium`]: reads the mirrored ghost state
///   (`neighbour.vel`, `neighbour.t`, `neighbour.mu`, `neighbour.kappa`) that
///   `field_efvm_ibm` wrote into the solid ghost cell, with `has_grad = false`.
#[inline]
pub fn viscous_neighbour_thermal(
    asker: &ViscousCellState,
    neighbour: &ViscousCellState,
    neighbour_is_solid: bool,
    solid_thermal: impl Borrow<SolidWallThermal>,
) -> ViscousCellState {
    if !neighbour_is_solid {
        return *neighbour;
    }
    match solid_thermal.borrow() {
        SolidWallThermal::Adiabatic => ViscousCellState {
            vel: [0.0; 3],
            t: asker.t,
            mu: asker.mu,
            kappa: asker.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
        SolidWallThermal::MovingAdiabatic => ViscousCellState {
            vel: neighbour.vel,
            t: asker.t,
            mu: asker.mu,
            kappa: asker.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
        SolidWallThermal::Isothermal(t_wall) => ViscousCellState {
            vel: neighbour.vel,
            t: 2.0 * *t_wall - asker.t,
            mu: neighbour.mu,
            kappa: neighbour.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
        SolidWallThermal::RadiativeEquilibrium { .. } | SolidWallThermal::Field(_) => {
            ViscousCellState {
                vel: neighbour.vel,
                t: neighbour.t,
                mu: neighbour.mu,
                kappa: neighbour.kappa,
                grad: [[0.0; 3]; 3],
                has_grad: false,
            }
        }
    }
}

/// Like [`viscous_neighbour_thermal`], also resolving [`SolidWallThermal::Field`]
/// at the solid neighbour's mesh cell index `neighbour_cell_idx`.
///
/// For both [`SolidWallThermal::Isothermal`] and [`SolidWallThermal::Field`],
/// synthesizes `t = 2 * t_wall - asker.t` from
/// [`SolidWallThermal::wall_temperature`] so `T_face = t_wall` identically
/// without mutating the density-symmetric inviscid ghost state in
/// `state.u[solid]`.
#[inline]
pub fn viscous_neighbour_thermal_at(
    asker: &ViscousCellState,
    neighbour: &ViscousCellState,
    neighbour_is_solid: bool,
    neighbour_cell_idx: usize,
    solid_thermal: impl Borrow<SolidWallThermal>,
) -> ViscousCellState {
    if !neighbour_is_solid {
        return *neighbour;
    }
    let solid_thermal = solid_thermal.borrow();
    match solid_thermal {
        SolidWallThermal::Adiabatic => ViscousCellState {
            vel: [0.0; 3],
            t: asker.t,
            mu: asker.mu,
            kappa: asker.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
        SolidWallThermal::MovingAdiabatic => ViscousCellState {
            vel: neighbour.vel,
            t: asker.t,
            mu: asker.mu,
            kappa: asker.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
        SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_) => {
            let t_wall = solid_thermal.wall_temperature(neighbour_cell_idx).unwrap();
            ViscousCellState {
                vel: neighbour.vel,
                t: 2.0 * t_wall - asker.t,
                mu: neighbour.mu,
                kappa: neighbour.kappa,
                grad: [[0.0; 3]; 3],
                has_grad: false,
            }
        }
        SolidWallThermal::RadiativeEquilibrium { .. } => ViscousCellState {
            vel: neighbour.vel,
            t: neighbour.t,
            mu: neighbour.mu,
            kappa: neighbour.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        },
    }
}

/// Like [`viscous_neighbour_thermal_at`], accounting for non-uniform cell
/// spacing at solid↔fluid isothermal/field faces.
///
/// On a stretched Cartesian grid where the fluid cell (`asker`) has width
/// `w_asker` along the face axis and the solid neighbour centre sits at
/// distance `h_face = 0.5 * (w_asker + w_solid)`, the wall face sits at
/// distance `0.5 * w_asker` from the fluid cell centre. Linear extrapolation
/// through `T(x_face) = t_wall` gives
///
/// ```text
///   t_solid = T_asker - (2 * h_face / w_asker) * (T_asker - t_wall),
/// ```
///
/// so the two-point face gradient `(T_asker - t_solid) / h_face` equals
/// `(T_asker - t_wall) / (0.5 * w_asker)` identically on any stretched grid.
/// When `h_face == w_asker` (uniform spacing), this reduces bitwise to
/// `2 * t_wall - T_asker`.
#[inline]
pub fn viscous_neighbour_thermal_at_stretched(
    asker: &ViscousCellState,
    neighbour: &ViscousCellState,
    neighbour_is_solid: bool,
    neighbour_cell_idx: usize,
    solid_thermal: impl Borrow<SolidWallThermal>,
    h_face: f64,
    w_asker: f64,
) -> ViscousCellState {
    let mut s = viscous_neighbour_thermal_at(
        asker,
        neighbour,
        neighbour_is_solid,
        neighbour_cell_idx,
        solid_thermal.borrow(),
    );
    if neighbour_is_solid
        && matches!(
            solid_thermal.borrow(),
            SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_)
        )
        && (h_face - w_asker).abs() > 0.0
    {
        let t_wall = solid_thermal.borrow().wall_temperature(neighbour_cell_idx).unwrap();
        s.t = asker.t - (2.0 * h_face / w_asker) * (asker.t - t_wall);
    }
    s
}

/// Replace the thermal part of `neighbour`, the ghost behind a physical wall, by the values
/// that belong to the wall temperature `t_wall`.
///
/// `t_cell` is the temperature of the first cell, `width` its thickness, `h` the distance
/// between the two cell centres and `transport` the pair `(mu, kappa)` at the wall. The
/// two-point gradient over `h` then equals `(t_cell - t_wall) / (width / 2)`. The stored
/// ghost is not used, because its temperature is limited to stay positive.
///
/// [`viscous_system`] and `field_efvm_diag::wall_flux` both call this function, so that the
/// reported wall flux is the applied one.
#[inline]
pub fn apply_wall_temperature(
    neighbour: &mut ViscousCellState,
    t_cell: f64,
    t_wall: f64,
    h: f64,
    width: f64,
    transport: (f64, f64),
) {
    // Extrapolate only for the two-point gradient; evaluate transport at the face.
    neighbour.t = t_cell - (2.0 * h / width) * (t_cell - t_wall);
    (neighbour.mu, neighbour.kappa) = transport;
}

/// Accumulate the viscous (Navier–Stokes) terms into `state.rhs`, as a
/// conservative face-flux difference. The plain-reference core of
/// [`viscous_system`], so it can be unit-tested on a hand-built mesh and state
/// without assembling an `App`.
///
/// `mask` is the optional immersed-boundary solid mask: solid cells receive no
/// viscous RHS, and contribute no-slip/adiabatic wall values to their fluid
/// neighbours' faces (see [`viscous_neighbour`]).
///
/// Reads the per-axis cell-centre coordinates off the mesh centroids along one
/// representative line per axis, which assumes separable Cartesian coordinates —
/// the same assumption the pre-existing operator made for its y/z weights.
///
/// # Meshes with a halo
/// This function does not communicate. A rank-seam or halo-periodic ghost has no
/// gradient here, so each side of that face uses its own tangential gradient, the
/// two fluxes differ at `O(h)`, and neither momentum nor energy is conserved.
/// [`viscous_system`] exchanges the gradients ([`SeamGradients`]) and conserves both.
pub fn assemble_viscous<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
) {
    assemble_viscous_pr(mesh, state, mask, eos, visc, Prandtl::AIR);
}

/// [`assemble_viscous`] at an explicit Prandtl number.
///
/// The only difference is which `Pr` sets `k = cp mu / Pr` in the conduction
/// flux; everything else, including the exact order of the face-flux
/// differences, is shared. [`assemble_viscous`] is this function at
/// [`Prandtl::AIR`].
pub fn assemble_viscous_pr<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
) {
    assemble_viscous_pr_thermal(
        mesh,
        state,
        mask,
        eos,
        visc,
        pr,
        SolidWallThermal::Adiabatic,
    );
}

/// [`assemble_viscous_pr`] with an explicit [`SolidWallThermal`] policy for
/// immersed-boundary fluid↔solid faces.
///
/// Accepts either an owned [`SolidWallThermal`] or `&SolidWallThermal` via
/// [`Borrow`].
pub fn assemble_viscous_pr_thermal<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    solid_thermal: impl Borrow<SolidWallThermal>,
) {
    let solid_thermal = solid_thermal.borrow();
    let cells = viscous_cell_states_pr(mesh, &state.u, mask, eos, visc, pr);
    let coord = axis_centre_coords(mesh);
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    let uniform_wall_transport = match solid_thermal {
        SolidWallThermal::Isothermal(t_wall) => {
            let mu_w = visc.mu(*t_wall);
            let kappa_w = thermal_conductivity_cp(mu_w, eos.cp(*t_wall), pr);
            Some((mu_w, kappa_w))
        }
        SolidWallThermal::Adiabatic
        | SolidWallThermal::MovingAdiabatic
        | SolidWallThermal::RadiativeEquilibrium { .. }
        | SolidWallThermal::Field(_) => None,
    };
    let eval_wall_transport = |c_solid: usize| -> Option<(f64, f64)> {
        if let Some(pair) = uniform_wall_transport {
            return Some(pair);
        }
        if let SolidWallThermal::Field(_) = solid_thermal {
            let t_wall = solid_thermal.wall_temperature(c_solid).unwrap();
            let mu_w = visc.mu(t_wall);
            let kappa_w = thermal_conductivity_cp(mu_w, eos.cp(t_wall), pr);
            return Some((mu_w, kappa_w));
        }
        None
    };

    // The flux difference. Both faces of a cell along an axis are built from the
    // canonical (low-side, high-side) pair, so the shared face carries
    // bit-identical values for the two cells that own it.
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let interior = [i, j, k];
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue; // solid cells never receive viscous RHS
                }
                let sc = cells[c];
                let mut d = ConsVar::ZERO;

                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    let lo_solid = is_solid(c_lo);
                    let hi_solid = is_solid(c_hi);
                    let r = raw[axis];
                    let h_lo = coord[axis][r] - coord[axis][r - 1];
                    let h_hi = coord[axis][r + 1] - coord[axis][r];
                    let w_axis = mesh.spacing(axis, interior[axis]);
                    let mut s_lo = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &cells[c_lo],
                        lo_solid,
                        c_lo,
                        solid_thermal,
                        h_lo,
                        w_axis,
                    );
                    let mut s_hi = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &cells[c_hi],
                        hi_solid,
                        c_hi,
                        solid_thermal,
                        h_hi,
                        w_axis,
                    );
                    if lo_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_lo) {
                            s_lo.mu = mu_w;
                            s_lo.kappa = kappa_w;
                        }
                    }
                    if hi_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_hi) {
                            s_hi.mu = mu_w;
                            s_hi.kappa = kappa_w;
                        }
                    }

                    let f_lo = viscous_face_flux(axis, &s_lo, &sc, h_lo);
                    let f_hi = viscous_face_flux(axis, &sc, &s_hi, h_hi);

                    // Divide by the **cell thickness**: that is what makes
                    // Σ_c V_c RHS_c telescope to the boundary flux.
                    let inv_w = 1.0 / w_axis;
                    d.rho_u += (f_hi.stress[0] - f_lo.stress[0]) * inv_w;
                    d.rho_v += (f_hi.stress[1] - f_lo.stress[1]) * inv_w;
                    d.rho_w += (f_hi.stress[2] - f_lo.stress[2]) * inv_w;
                    d.rho_e += (f_hi.energy - f_lo.energy) * inv_w;
                }

                state.rhs[c] += d;
            }
        }
    }
}

/// Per-axis cell-centre coordinates, ghost layers included, read off the mesh
/// centroids along one representative line per axis. Assumes separable Cartesian
/// coordinates — the same assumption the pre-2026-12 operator made for its y/z
/// weights.
pub fn axis_centre_coords<M: StructuredMesh>(mesh: &M) -> Vec<Vec<f64>> {
    let ng = mesh.n_ghost();
    let total = mesh.total_dims();
    (0..3)
        .map(|axis| {
            (0..total[axis])
                .map(|r| {
                    let mut raw = [ng, ng, ng];
                    raw[axis] = r;
                    mesh.cell_centroid(mesh.idx_raw(raw[0], raw[1], raw[2]))[axis]
                })
                .collect()
        })
        .collect()
}

/// Build the per-cell viscous state for every cell: primitives, transport
/// coefficients, and the centred velocity gradient for owned fluid cells.
///
/// Public because this is half of the operator's input: a validation harness that
/// wants the viscous flux through a particular face calls this, then
/// [`viscous_face_flux`], and gets exactly the numbers [`assemble_viscous`] used.
pub fn viscous_cell_states<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
) -> Vec<ViscousCellState> {
    viscous_cell_states_pr(mesh, u, mask, eos, visc, Prandtl::AIR)
}

/// [`viscous_cell_states`] at an explicit Prandtl number — the `kappa` of every
/// returned [`ViscousCellState`] is `cp(T) mu / Pr`. [`viscous_cell_states`] is
/// this function at [`Prandtl::AIR`].
pub fn viscous_cell_states_pr<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
) -> Vec<ViscousCellState> {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let coord = axis_centre_coords(mesh);
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);

    // Primitive + transport cache. Ghost entries matter (their BC- or halo-filled
    // state supplies the wall/inflow gradients); corner/edge ghost entries are
    // never read — nothing below indexes a diagonal neighbour.
    let mut cells: Vec<ViscousCellState> = u
        .iter()
        .map(|u| {
            let p = eos.cons_to_prim(u);
            let mu = visc.mu(p.t);
            ViscousCellState {
                vel: [p.u, p.v, p.w],
                t: p.t,
                mu,
                kappa: thermal_conductivity_cp(mu, eos.cp_state(u), pr),
                grad: [[0.0; 3]; 3],
                has_grad: false,
            }
        })
        .collect();

    // Centred velocity gradients, owned fluid cells only.
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                // A solid neighbour is a no-slip wall: u = 0.
                let vel = |n: usize| if is_solid(n) { [0.0; 3] } else { cells[n].vel };
                cells[c].grad = seam::centred_velocity_gradient(mesh, &coord, raw, vel);
                cells[c].has_grad = true;
            }
        }
    }
    cells
}

/// [`assemble_viscous_pr_thermal`] augmented with per-cell eddy viscosity
/// (`mu_eff = mu + mu_t`, `kappa_eff = cp * (mu/Pr + mu_t/Pr_t)`) and optional
/// isotropic turbulent normal stress `-2/3 rho k delta_ij`.
///
/// Only invoked by [`viscous_system`] when [`EddyViscosity`] is registered in
/// [`FieldRegistry`]; laminar runs never enter this function and remain
/// bit-for-bit unchanged.
#[allow(clippy::too_many_arguments)]
pub fn assemble_viscous_pr_thermal_turb<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eddy: &EddyViscosity,
    eos: &E,
    model: TransportModel,
    pr_t: TurbulentPrandtl,
    solid_thermal: impl Borrow<SolidWallThermal>,
    normal_stress: bool,
) {
    let cells = viscous_cell_states_pr_turb(mesh, &state.u, mask, eddy, eos, model, pr_t);
    accumulate_viscous_turb(
        mesh,
        state,
        mask,
        eddy,
        eos,
        model,
        solid_thermal.borrow(),
        normal_stress,
        &cells,
        None,
    );
}

/// The face-flux difference of [`assemble_viscous_pr_thermal_turb`] for given cell states.
#[allow(clippy::too_many_arguments)]
fn accumulate_viscous_turb<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eddy: &EddyViscosity,
    eos: &E,
    model: TransportModel,
    solid_thermal: &SolidWallThermal,
    normal_stress: bool,
    cells: &[ViscousCellState],
    walls: Option<&WallFaceTemperatures>,
) {
    let coord = axis_centre_coords(mesh);
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    let uniform_wall_transport = match solid_thermal {
        SolidWallThermal::Isothermal(t_wall) => Some(model.eval(*t_wall, eos.cp(*t_wall))),
        SolidWallThermal::Adiabatic
        | SolidWallThermal::MovingAdiabatic
        | SolidWallThermal::RadiativeEquilibrium { .. }
        | SolidWallThermal::Field(_) => None,
    };
    let eval_wall_transport = |c_solid: usize| -> Option<(f64, f64)> {
        if let Some(pair) = uniform_wall_transport {
            return Some(pair);
        }
        if let SolidWallThermal::Field(_) = solid_thermal {
            let t_wall = solid_thermal.wall_temperature(c_solid).unwrap();
            return Some(model.eval(t_wall, eos.cp(t_wall)));
        }
        None
    };

    // Replace only the molecular terms, retaining the SST wall treatment.
    let physical_transport = |other: usize, tw: f64| {
        let ghost = cells[other];
        let (mu_g, k_g) = model.eval(ghost.t, eos.cp_state(&state.u[other]));
        let (mu_w, k_w) = model.eval(tw, eos.cp(tw));
        (mu_w + (ghost.mu - mu_g), k_w + (ghost.kappa - k_g))
    };

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let interior = [i, j, k];
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                let sc = cells[c];
                let mut d = ConsVar::ZERO;
                let rho_k_c = if normal_stress { state.u[c].rho * eddy.k[c] } else { 0.0 };

                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    let lo_solid = is_solid(c_lo);
                    let hi_solid = is_solid(c_hi);
                    let r = raw[axis];
                    let h_lo = coord[axis][r] - coord[axis][r - 1];
                    let h_hi = coord[axis][r + 1] - coord[axis][r];
                    let w_axis = mesh.spacing(axis, interior[axis]);
                    let mut s_lo = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &cells[c_lo],
                        lo_solid,
                        c_lo,
                        solid_thermal,
                        h_lo,
                        w_axis,
                    );
                    let mut s_hi = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &cells[c_hi],
                        hi_solid,
                        c_hi,
                        solid_thermal,
                        h_hi,
                        w_axis,
                    );
                    if lo_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_lo) {
                            s_lo.mu = mu_w;
                            s_lo.kappa = kappa_w;
                        }
                    } else if interior[axis] == 0 {
                        if let Some(tw) = walls.and_then(|w| w.get(c, c_lo, &state.u[c_lo])) {
                            let pair = physical_transport(c_lo, tw);
                            apply_wall_temperature(&mut s_lo, sc.t, tw, h_lo, w_axis, pair);
                        }
                    }
                    if hi_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_hi) {
                            s_hi.mu = mu_w;
                            s_hi.kappa = kappa_w;
                        }
                    } else if interior[axis] + 1 == [ni, nj, nk][axis] {
                        if let Some(tw) = walls.and_then(|w| w.get(c, c_hi, &state.u[c_hi])) {
                            let pair = physical_transport(c_hi, tw);
                            apply_wall_temperature(&mut s_hi, sc.t, tw, h_hi, w_axis, pair);
                        }
                    }

                    let mut f_lo = viscous_face_flux(axis, &s_lo, &sc, h_lo);
                    let mut f_hi = viscous_face_flux(axis, &sc, &s_hi, h_hi);

                    if normal_stress {
                        let rho_k_lo = if is_solid(c_lo) {
                            0.0
                        } else {
                            state.u[c_lo].rho * eddy.k[c_lo]
                        };
                        let rho_k_hi = if is_solid(c_hi) {
                            0.0
                        } else {
                            state.u[c_hi].rho * eddy.k[c_hi]
                        };
                        let tnn_lo = -(2.0 / 3.0) * 0.5 * (rho_k_lo + rho_k_c);
                        let tnn_hi = -(2.0 / 3.0) * 0.5 * (rho_k_c + rho_k_hi);
                        f_lo.stress[axis] += tnn_lo;
                        f_hi.stress[axis] += tnn_hi;
                        f_lo.energy += tnn_lo * 0.5 * (s_lo.vel[axis] + sc.vel[axis]);
                        f_hi.energy += tnn_hi * 0.5 * (sc.vel[axis] + s_hi.vel[axis]);
                    }

                    let inv_w = 1.0 / w_axis;
                    d.rho_u += (f_hi.stress[0] - f_lo.stress[0]) * inv_w;
                    d.rho_v += (f_hi.stress[1] - f_lo.stress[1]) * inv_w;
                    d.rho_w += (f_hi.stress[2] - f_lo.stress[2]) * inv_w;
                    d.rho_e += (f_hi.energy - f_lo.energy) * inv_w;
                }

                state.rhs[c] += d;
            }
        }
    }
}

/// [`viscous_cell_states_pr`] with effective turbulent transport
/// `mu_eff = mu + mu_t` and `kappa_eff = cp * (mu/Pr + mu_t/Pr_t)`.
#[allow(clippy::too_many_arguments)]
pub fn viscous_cell_states_pr_turb<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eddy: &EddyViscosity,
    eos: &E,
    model: TransportModel,
    pr_t: TurbulentPrandtl,
) -> Vec<ViscousCellState> {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let coord = axis_centre_coords(mesh);
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    let pr_t_wrap = Prandtl(pr_t.0);

    let mut cells: Vec<ViscousCellState> = u
        .iter()
        .enumerate()
        .map(|(c, u)| {
            let p = eos.cons_to_prim(u);
            let cp = eos.cp_state(u);
            let (mu_lam, kappa_lam) = model.eval(p.t, cp);
            let mu_t = eddy.mu_t[c];
            let mu = mu_lam + mu_t;
            let kappa = kappa_lam + thermal_conductivity_cp(mu_t, cp, pr_t_wrap);
            ViscousCellState {
                vel: [p.u, p.v, p.w],
                t: p.t,
                mu,
                kappa,
                grad: [[0.0; 3]; 3],
                has_grad: false,
            }
        })
        .collect();

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                // A solid neighbour is a no-slip wall: u = 0.
                let vel = |n: usize| if is_solid(n) { [0.0; 3] } else { cells[n].vel };
                cells[c].grad = seam::centred_velocity_gradient(mesh, &coord, raw, vel);
                cells[c].has_grad = true;
            }
        }
    }
    cells
}

/// `Setup`: refuse a run whose [`IdealGas`] resource is another gas than its [`EosResource`].
///
/// The inviscid flux, the boundary conditions and the time step use the [`EosResource`]. The
/// viscous operators and the turbulence model use an [`IdealGas`] resource where there is one,
/// for temperature and specific heat. With two different gases they would conduct heat at
/// another temperature than the one that the flow has.
///
/// [`SolverPlugin`], [`CfdCorePlugin`] and the axisymmetric solver plugin register this
/// system first. It compares whenever one of the two resources was replaced, also during a
/// run. An app that registers the solver systems by hand can add it in the same way.
///
/// # Panics
/// On every rank that has two different gases, before the flow is advanced.
pub fn refuse_two_gases(
    gas: Option<Res<IdealGas>>,
    eos: Res<EosResource>,
    // The pair found equal. It keeps the equation of state alive, so that a new one cannot
    // have the same address.
    mut same: Local<Option<(IdealGas, Arc<dyn Eos>)>>,
) {
    let Some(gas) = gas.as_deref() else { return };
    let known = same.as_ref().is_some_and(|(g, e)| {
        (g.gamma, g.r_gas) == (gas.gamma, gas.r_gas) && Arc::ptr_eq(e, &eos.0)
    });
    if known {
        return;
    }
    if let Some(difference) = gas_difference(gas, &*eos.0) {
        panic!(
            "this run has two different gases: {difference}. The viscous operators would use \
             the IdealGas resource and the other operators the EosResource. Add only one gas \
             plugin; for an ideal gas of your own, replace both resources with the same gas: \
             add_resource(gas) and add_resource(EosResource(Arc::new(gas)))"
        );
    }
    *same = Some((*gas, eos.0.clone()));
}

// Keep the concrete fast path without exceeding the scheduler's ten-parameter limit.
fn viscous_gas_system(gas: Option<Res<IdealGas>>, mut scratch: ResMut<ViscousScratch>) {
    scratch.ideal_gas = gas.as_deref().copied();
}

/// `Flux` (after the inviscid sweep): add the viscous Navier–Stokes terms to the
/// RHS — the stress divergence `∇·τ`, the shear work `∇·(τ·u)` and the Fourier
/// conduction `−∇·q`, all as one conservative face-flux difference.
///
/// Uses the allocation-free SoA [`assemble_viscous_soa`] path with
/// [`ViscousScratch`] when registered (registered automatically by
/// [`SolverPlugin`] when `SolverConfig::viscous` is `true`). Transport is taken
/// from `Res<TransportModel>` when registered, otherwise constructed from the
/// registered [`Viscosity`] plus [`Prandtl`] (air's 0.72 when absent).
/// When [`EddyViscosity`] is registered by a RANS plugin, effective turbulent
/// viscosity and conductivity are included; otherwise the laminar path runs
/// unchanged bit-for-bit.
#[allow(clippy::too_many_arguments)]
pub fn viscous_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    solid_thermal: Option<Res<SolidWallThermal>>,
    mut walls: Option<ResMut<WallFaceTemperatures>>,
    scratch: Option<ResMut<ViscousScratch>>,
    turb_transport: Option<Res<TurbulentTransport>>,
) {
    let model = match transport.as_deref() {
        Some(t) => *t,
        None => {
            let pr = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
            TransportModel::from_resources(*visc, pr)
        }
    };
    let default_st = SolidWallThermal::Adiabatic;
    let st = solid_thermal.as_deref().unwrap_or(&default_st);
    let mask = reg.get::<SolidMask>(); // None when no IBM is registered
    let eddy = reg.get::<EddyViscosity>(); // None when no RANS model is registered
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    if let Some(walls) = walls.as_deref_mut() {
        walls.apply(&state.u);
    }
    let mut local = ViscousScratch::default();
    let mut registered = scratch;
    let sc: &mut ViscousScratch = registered.as_deref_mut().unwrap_or(&mut local);
    let gas = sc.ideal_gas;
    sc.seam.require_fresh(mesh.halo_plan());
    if let Some(eddy) = eddy.as_deref() {
        let tt = turb_transport.as_deref().copied().unwrap_or_default();
        let eos: &dyn Eos = match gas.as_ref() {
            Some(gas) => gas,
            None => &*eos.0,
        };
        let mask = mask.as_deref();
        let mut cells =
            viscous_cell_states_pr_turb(&*mesh, &state.u, mask, eddy, eos, model, tt.pr_t);
        sc.seam.apply(mesh.halo_plan(), &mut cells);
        accumulate_viscous_turb(
            &*mesh,
            &mut state,
            mask,
            eddy,
            eos,
            model,
            st,
            tt.normal_stress,
            &cells,
            walls.as_deref(),
        );
    } else if let Some(gas) = gas.as_ref() {
        viscous_soa::assemble_viscous_soa_with_walls(
            &*mesh, &mut state, mask.as_deref(), gas, model, st, sc, walls.as_deref(),
        );
    } else {
        viscous_soa::assemble_viscous_soa_eos_with_walls(
            &*mesh, &mut state, mask.as_deref(), &*eos.0, model, st, sc, walls.as_deref(),
        );
    }
}

/// The **one** inviscid signal-speed estimate used by *both* CFL paths.
///
/// ```text
///                    |u_x| + a     |u_y| + a     |u_z| + a
///     lambda(cell) = ----------- + ----------- + -----------
///                        h_x           h_y           h_z
/// ```
///
/// with `a` the sound speed and `h_i` the cell's **directional size** along axis
/// `i` (see [`directional_cell_sizes`]). The step is then `dt = cfl / max_cells
/// lambda`, so the configured `cfl` is exactly the sum of the three directional
/// Courant numbers, and `cfl = 1` is the scheme's stability limit.
///
/// # Why the sum, and not a min or a cube-root
///
/// Langseth & LeVeque, *A wave propagation method for three-dimensional
/// hyperbolic conservation laws*, J. Comput. Phys. **165** (2000) 126-166
/// (doi:10.1006/jcph.2000.6606) define the *directional Courant numbers* of a
/// linear 3-D system `q_t + A q_x + B q_y + C q_z = 0` in their **Eq. (60)**:
///
/// ```text
///     omega_1 = (dt/dx) max_p |lambda^p|,
///     omega_2 = (dt/dy) max_q |mu^q|,
///     omega_3 = (dt/dz) max_l |nu^l|,
/// ```
///
/// i.e. per axis, the time step times the largest characteristic speed along
/// that axis over the cell size along that axis. Their **Eq. (64)** states the
/// von Neumann criterion `T(omega) = max_{xi,eta,theta} |T| <= 1`. Applying it in
/// their section 4.1 to the **donor-cell upwind** method — their Method (1,0,0),
/// the scheme with one-dimensional Riemann problems at the faces and *no*
/// transverse/corner-coupling terms — gives the amplification factor
/// `T^100 = 1 - sum_d omega_d (1 - e^{-i theta_d})` and the conclusion, displayed
/// (unnumbered) in that section:
///
/// ```text
///     omega_1 + omega_2 + omega_3 <= 1.
/// ```
///
/// They note this is strictly more restrictive than the `max(omega_d) <= 1` of
/// their Eq. (61), which only the transverse-coupled methods reach, and that on
/// the diagonal the donor-cell method is stable only for `omega_d <= 1/3`.
///
/// [`flux_system`] is exactly that scheme: a face-normal Riemann flux scattered
/// to the two adjacent cells, with no transverse propagation and no corner
/// coupling. So the **sum** is the condition that applies here, and the
/// per-direction `min` used by dimensionally-unsplit CTU codes does not. For the
/// Euler system the largest characteristic speed along axis `i` is `|u_i| + a`,
/// which turns Eq. (60) into the three terms above.
///
/// `Rk3Integrator` is the Gottlieb-Shu TVD/SSP three-stage scheme, a convex
/// combination of forward-Euler stages with SSP coefficient 1, so the
/// forward-Euler bound carries over to it unchanged at the same `dt`.
///
/// # Bit-exact agreement of the two paths
///
/// On an axis-aligned box `h_i` is the box's own edge length along `i` (exactly —
/// see [`directional_cell_sizes`]), so [`cfl_system`]'s structured evaluation and
/// [`cfl_generic_system`]'s face-geometry evaluation are the *same formula*
/// evaluated two ways. They agree to round-off, not bitwise: the structured path
/// reads `dx_i` directly while the generic path forms `V / S_i`, and those differ
/// in the last ulp. `examples/bench_cfl_consistency` gates that difference.
#[inline]
pub fn inviscid_lambda(vel: Vec3, a: f64, h: [f64; 3]) -> f64 {
    (vel[0].abs() + a) / h[0] + (vel[1].abs() + a) / h[1] + (vel[2].abs() + a) / h[2]
}

/// The **one** diffusive (viscous + Fourier-conduction) rate used by *both* CFL
/// paths and by `field_efvm_steady`'s local step.
///
/// ```text
///                               /   1       1       1   \
///     lambda_diff(cell) = 2 D  |  ----- + ----- + -----  |,
///                               \  h_x^2   h_y^2   h_z^2 /
///
///                     mu        /  4   gamma \
///     D           =  ----  max |  --- , ----- |
///                     rho       \  3     Pr  /
/// ```
///
/// added to [`inviscid_lambda`] to make the single `lambda` whose reciprocal is
/// the step: `dt = cfl / lambda`. So the configured `cfl` is still "the fraction
/// of the stability limit we take", and `cfl = 1` is still the limit, now for the
/// viscous system and not only the inviscid one.
///
/// # 1. Where the `2 D sum_i 1/h_i^2` comes from
///
/// Forward Euler on `q_t = D q_xx` with the central second difference has
/// amplification factor `1 - 4 (D dt / h^2) sin^2(theta/2)`, so `|G| <= 1` iff
/// the *diffusion number* `D dt / h^2 <= 1/2`. Summing the per-axis symbols of
/// the three-axis operator (the axes are independent in the symbol, exactly as in
/// [`inviscid_lambda`]'s directional-Courant sum) gives
/// `D dt sum_i 1/h_i^2 <= 1/2`, i.e. `2 D dt sum_i 1/h_i^2 <= 1`. That is the
/// expression above with `dt = cfl / lambda_diff` and `cfl <= 1`.
///
/// Primary source for the bound, by equation number: Zhang, Boyd & Ling,
/// *Direct numerical simulation of compressible interfacial multiphase flows
/// using a mass-momentum-energy consistent volume-of-fluid method*,
/// arXiv:**2311.08510v1** (preprint submitted to *Computers and Fluids*,
/// 16 Nov 2023). Its **page 21, Eq. (59)** defines the diffusion number
/// `D_n = nu_n dt / (dx)^2` for an explicitly integrated diffusion flux, and the
/// sentence immediately after it states the bound:
///
/// ```text
///     "and D_n < 1/2, 1/4, and 1/6 for diffusion equations in 1D, 2D and 3D,
///      respectively."
/// ```
///
/// Those are exactly `1/(2d)` for `d = 1, 2, 3`, which is what the sum above
/// returns on an isotropic grid (`h_i = h`): `2 D dt d / h^2 <= 1` is
/// `D dt / h^2 <= 1/(2d)`. The sum form is the anisotropic generalisation and is
/// the one the code evaluates, because the meshes here are not isotropic.
///
/// The per-axis `h^2/nu` shape of the viscous step limit is stated independently
/// as **Eq. (11), p. 3** of arXiv:**2204.00393v1** (Chamarthi, Bokor & Frankel,
/// *On the Importance of High-Frequency Damping in High-Order Conservative
/// Finite-Difference Schemes for Viscous Fluxes*), as
/// `dt_viscous = min_{j,i} ( (1/alpha) dx_j^2 / nu , (1/alpha) dy_i^2 / nu )`,
/// with `alpha` the scheme's damping constant; that note also records that "the
/// viscous time step restriction is important for stable computations".
///
/// # 2. Why `D` is a `max` over two diffusivities, and why `gamma/Pr` is one of them
///
/// `D` is the largest diffusivity anywhere in the parabolic operator
/// [`assemble_viscous`] assembles, because the bound above has to hold for every
/// mode the operator damps:
///
/// * **Momentum, direction-normal (dilatational) component.** With Stokes'
///   hypothesis the second viscosity is `lambda_v = -2/3 mu`, so
///   `tau_xx = (lambda_v + 2 mu) u_x + lambda_v (v_y + w_z) = 4/3 mu u_x - 2/3 mu (v_y + w_z)`
///   and the `x`-momentum equation's `d tau_xx / dx` contributes
///   `(4/3) nu u_xx`. The diffusivity of the normal velocity component is
///   therefore `(4/3) nu`, **not** `nu`. Primary source for the `4/3`:
///   arXiv:2204.00393v1, **Eq. (6), p. 2** gives
///   `tau_xx = (2/3) mu (2 u_x - v_y)`, whose 1-D reduction is written out as
///   `tau = (4/3) mu u_x` in that note's **Eq. (13), p. 3**. The tangential
///   components diffuse at `nu`, which is smaller, so they never set the limit.
///
/// * **Energy / temperature.** The conduction flux is `q = -k grad T` with
///   `k = cp mu / Pr` (arXiv:2204.00393v1, **Eq. (7), p. 2**). The conserved
///   variable this solver integrates is the **total energy density**
///   [`field_efvm_state::ConsVar::rho_e`], and at frozen density and velocity
///   `rho_e = rho cv T + ke`, so `-div q` drives
///   `T_t = (k / (rho cv)) T_xx`. With `cv = cp / gamma` that diffusivity is
///
///   ```text
///       k / (rho cv) = gamma k / (rho cp) = gamma nu / Pr.
///   ```
///
///   The factor `gamma` is **not** optional: `k/(rho cp) = nu/Pr` is the
///   diffusivity of the *entropy mode of the linearised system at constant
///   pressure*, which is a different (smaller, by `gamma`) number from the
///   diffusivity of the conserved total-energy equation the scheme actually
///   marches. At air's `gamma = 1.4`, `Pr = 0.72`, `gamma/Pr = 1.944` against
///   `nu/Pr = 1.389` and `4/3 = 1.333` — so conduction, not viscosity, sets the
///   limit for air, and the `nu` this code used before 2026-12-05 was too small
///   by **1.944x**.
///
/// `max(4/3, gamma/Pr)` crosses over at `Pr = 3 gamma / 4 = 1.05` for
/// `gamma = 1.4`: every gas with `Pr < 1.05`, which is every gas this solver
/// runs, is conduction-limited, and the limit is then linear in `1/Pr`.
/// `examples/bench_cfl_diffusive_limit` gates that `1/Pr` scaling and the
/// conduction-off reduction.
///
/// # 3. What this is *not*
///
/// * It is not a bound on the coupled advection–diffusion operator. `lambda_inv +
///   lambda_diff` is the standard conservative combination — each term is the
///   reciprocal step its own operator admits — and it is what the one-formula
///   `dt` in this crate has always summed. A sharp joint von Neumann bound for
///   the full discretisation is tighter in neither term and is not claimed here;
///   `examples/bench_cfl_diffusive_limit` *measures* the actual maximum stable
///   `cfl` by bisection instead of asserting one.
/// * `Rk3Integrator` (Gottlieb–Shu TVD/SSP-RK3, SSP coefficient 1) inherits the
///   forward-Euler bound at the same `dt`, so the bound above is sufficient for
///   it; its real-axis stability interval is in fact ~25% longer than Euler's,
///   which is visible in the bisected `cfl` and is reported, not assumed.
/// * `mu` here is whatever [`field_efvm_eos::Viscosity`] returns at the cell's
///   temperature, i.e. the same `mu` [`assemble_viscous`] uses. There is no
///   turbulent part.
#[inline]
pub fn diffusive_lambda(mu: f64, rho: f64, gamma: f64, pr: Prandtl, h: [f64; 3]) -> f64 {
    2.0 * max_diffusivity(mu, rho, gamma, pr)
        * (1.0 / (h[0] * h[0]) + 1.0 / (h[1] * h[1]) + 1.0 / (h[2] * h[2]))
}

/// Turbulent counterpart of [`diffusive_lambda`], including eddy viscosity
/// `mu_t` and turbulent Prandtl number `pr_t`.
#[inline]
pub fn diffusive_lambda_turbulent(
    mu: f64,
    mu_t: f64,
    rho: f64,
    gamma: f64,
    pr: Prandtl,
    pr_t: TurbulentPrandtl,
    h: [f64; 3],
) -> f64 {
    let mu_t_pos = mu_t.max(0.0);
    let nu_eff = (mu + mu_t_pos) / rho;
    let nu_normal = (4.0 / 3.0) * nu_eff;
    let alpha_energy = gamma * (mu / pr.0 + mu_t_pos / pr_t.0) / rho;
    let d_max = nu_normal.max(alpha_energy);
    2.0 * d_max * (1.0 / (h[0] * h[0]) + 1.0 / (h[1] * h[1]) + 1.0 / (h[2] * h[2]))
}

/// The diffusive rate of one cell with the state `u` and the sizes `h`, for the transport of the
/// run: [`diffusive_lambda`], or [`diffusive_lambda_turbulent`] with `eddy`, the eddy viscosity
/// of the cell and the turbulent Prandtl number.
///
/// Every CFL system and the local time step of `field_efvm_steady` add this to their inviscid
/// rate, so that no local step can pass the limit of its cell.
#[inline]
pub fn cell_diffusive_lambda(
    u: &ConsVar,
    eos: &dyn Eos,
    model: &TransportModel,
    eddy: Option<(f64, TurbulentPrandtl)>,
    h: [f64; 3],
) -> f64 {
    let mu = model.mu(eos.cons_to_prim(u).t);
    let gamma = eos.gamma_state(u);
    match eddy {
        Some((mu_t, pr_t)) => {
            diffusive_lambda_turbulent(mu, mu_t, u.rho, gamma, model.prandtl, pr_t, h)
        }
        None => diffusive_lambda(mu, u.rho, gamma, model.prandtl, h),
    }
}

/// The largest diffusivity in the compressible Navier–Stokes parabolic operator,
/// `D = (mu/rho) max(4/3, gamma/Pr)` — term 2 of [`diffusive_lambda`], split out
/// so a gate can check the diffusivity choice without the mesh.
///
/// `Pr = +inf` switches conduction off and returns the momentum-only value
/// `(4/3) mu/rho`.
#[inline]
pub fn max_diffusivity(mu: f64, rho: f64, gamma: f64, pr: Prandtl) -> f64 {
    let nu = mu / rho;
    // Dilatational (normal-component) momentum diffusivity, Stokes' hypothesis.
    let nu_normal = 4.0 / 3.0 * nu;
    // Conserved-total-energy diffusivity, k/(rho cv) = gamma nu / Pr.
    let alpha_energy = gamma * nu / pr.0;
    if alpha_energy > nu_normal {
        alpha_energy
    } else {
        nu_normal
    }
}

/// Per-cell **directional sizes** `[h_x, h_y, h_z]` for an arbitrary [`FvMesh`],
/// built from the cell's own faces:
///
/// ```text
///     h_i = V / S_i,     S_i = 1/2 * sum_{f in faces(cell)} |(A_f n_f) . e_i|
/// ```
///
/// `S_i` is the cell's projected area normal to axis `i`. For an axis-aligned box
/// of edges `(dx, dy, dz)` the two faces normal to `x` each contribute `dy*dz`,
/// so `S_x = dy*dz` and `h_x = (dx*dy*dz)/(dy*dz) = dx` — **exactly** `dx`, at any
/// aspect ratio. On an octree forest a coarse cell facing four refined neighbours
/// sees four sub-faces of area `A/4`, which sum back to `A`, so the identity
/// survives hanging nodes. On a general polyhedron it degrades gracefully to the
/// usual "volume over projected area" length scale.
///
/// A face is visited once by [`FvMesh::for_each_face`], so the sum accumulates
/// into *both* `owner` and `other`; `owner` is always a local cell, so every
/// local cell collects all of its own faces (an owned cell that only ever appears
/// as some other cell's `other` — a coarse cell behind a refined seam — collects
/// them that way). The returned entry for a non-local (ghost) cell is
/// `[inf; 3]` and must not be used.
///
/// If a cell has no face area projected on some axis (a degenerate or
/// lower-dimensional cell), that `h_i` is `+inf`, which contributes nothing to
/// [`inviscid_lambda`] — the correct limit, since nothing is transported along an
/// axis with no face area.
///
/// Cost: one pass over the face list plus one over the cells, i.e. about a third
/// of one RK3 step's face work. It is recomputed every step because `FvMesh`
/// exposes no geometry-revision counter to invalidate a cache against; see the
/// FOLLOWUP in `examples/bench_cfl_consistency/README.md`.
pub fn directional_cell_sizes<M: FvMesh>(mesh: &M) -> Vec<[f64; 3]> {
    let n = mesh.n_cells_total();
    let mut acc = vec![[0.0f64; 3]; n];
    mesh.for_each_face(&mut |f| {
        let [ax, ay, az] = f.area_normal;
        let proj = [ax.abs(), ay.abs(), az.abs()];
        for (dst, add) in acc[f.owner].iter_mut().zip(proj) {
            *dst += add;
        }
        for (dst, add) in acc[f.other].iter_mut().zip(proj) {
            *dst += add;
        }
    });
    for (c, cell) in acc.iter_mut().enumerate() {
        if !mesh.is_local_cell(c) {
            *cell = [f64::INFINITY; 3];
            continue;
        }
        let v = mesh.cell_volume(c);
        for s in cell.iter_mut() {
            // 0.5 * (A + A) == A exactly in IEEE-754, so the box identity below
            // is not disturbed by the halving.
            let proj = 0.5 * *s;
            *s = if proj > 0.0 { v / proj } else { f64::INFINITY };
        }
    }
    acc
}

/// `Setup`: CFL timestep for a **general** (possibly unstructured / adaptive)
/// `FvMesh`.
///
/// Uses the same estimate as [`cfl_system`] — [`inviscid_lambda`] plus, when
/// `SolverConfig::viscous`, [`diffusive_lambda`] — over the cell's directional
/// sizes from [`directional_cell_sizes`], so a forest run and a structured run at
/// the same configured `cfl` take the same step on the same geometry.
///
/// Since 2026-12-05 that includes the **diffusive** term. It was inviscid-only
/// before, on the argument that the viscous limit needed structured spacing; it
/// does not — `h_i = V / S_i` is a per-axis length on any `FvMesh`, and it is the
/// same `h_i` the inviscid term already uses. The generic path has no viscous
/// *operator* yet (no `StructuredMesh`, so no [`viscous_system`]), so with
/// today's plugins `config.viscous` is false here and the branch is dead; it is
/// written anyway so that the diffusive limit cannot be the thing that is missing
/// when a generic viscous operator lands.
///
/// Before 2026-12-05 this used `3 * (|V| + a) / volume^(1/3)`, which on a cube is
/// larger than the formula above by `3|V| - (|u|+|v|+|w|)` over the cell size and
/// so took a needlessly small step — a factor of 2.3 on a strong-shock case —
/// making every forest-vs-structured comparison in this repo a comparison at two
/// different temporal resolutions. `examples/bench_cfl_consistency` gates against
/// that returning.
///
/// # Panics
/// On every rank, if an owned fluid cell has a non-finite or non-positive state,
/// unless [`record_unusable_states`] was called.
// Nine arguments, none of which can be grouped: every one is a resource the
// GRASS scheduler injects *by type*, so a struct wrapper would simply not be
// injectable. Same situation as `field_efvm_steady::local_time_step_system`. The three
// `Option<Res<_>>` are what let one CFL system serve both an inviscid app, which
// registers no transport resources at all, and a viscous one.
#[allow(clippy::too_many_arguments)]
pub fn cfl_generic_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    visc: Option<Res<Viscosity>>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    if let Some(dt) = config.fixed_dt {
        let eos: &dyn Eos = &*eos.0;
        sstate.set_fixed_step(dt, eos, &*comm.0, || {
            let state = reg.expect::<CfdState>("CfdState not registered");
            let mask = reg.get::<SolidMask>();
            let cells = (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c));
            first_unusable(cells, &*mesh, &state.u, mask.as_deref(), eos)
        });
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let eddy = reg.get::<EddyViscosity>();
    let prt = pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR);
    let eos: &dyn Eos = &*eos.0;
    let pr_fallback = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
    let model = if config.viscous {
        Some(match transport.as_deref() {
            Some(t) => *t,
            None => {
                let v = *visc.as_deref().expect(
                    "SolverConfig::viscous = true needs Res<Viscosity> or Res<TransportModel> \
                     for the diffusive CFL limit (add IdealGasPlugin or ThermallyPerfectGasPlugin)",
                );
                TransportModel::from_resources(v, pr_fallback)
            }
        })
    } else {
        None
    };
    let h = directional_cell_sizes(&*mesh);
    let mask = reg.get::<SolidMask>();
    let mut scan = CflScan::default();
    for (c, hc) in h.iter().enumerate() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = &state.u[c];
        let a = eos.sound_speed(u);
        let mut lambda = inviscid_lambda(u.velocity(), a, *hc);
        if let Some(model) = model.filter(|_| a > 0.0) {
            // Same rate, same `h_i` the inviscid term used — so a
            // forest run and a structured run take the same viscous step on the
            // same geometry, exactly as they already did for the inviscid one.
            let eddy = eddy.as_deref().map(|ev| (ev.mu_t[c], prt));
            lambda += cell_diffusive_lambda(u, eos, &model, eddy, *hc);
        }
        let solid = mask.as_ref().is_some_and(|m| m.solid[c]);
        scan.add(u, a, lambda, solid, || mesh.cell_centroid(c));
    }
    scan.set_time_step(config.cfl, eos, &*comm.0, &mut sstate);
}

/// `Update`: advance the conserved state by one integrator substep, stepping the
/// RK state machine and (on a completed step) the clock.
pub fn update_system(
    reg: Res<FieldRegistry>,
    integ: Res<TimeIntegratorResource>,
    mut sstate: ResMut<SolverState>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let result = integ.integrator().substep(&mut state, sstate.dt, sstate.rk_stage);
    sstate.rk_stage = result.next_stage;
    if result.completed_step {
        sstate.step += 1;
        sstate.time += sstate.dt;
    }
}

/// `PostUpdate`: at the end of a time step, sum the inflow faces that did not fit the gas inside over all
/// ranks, and say so the first time. Without such an inflow it does nothing, also no reduction.
fn inflow_misfit_step_system(
    misfits: Option<ResMut<InflowMisfits>>,
    sstate: Res<SolverState>,
    comm: Option<Res<CommResource>>,
) {
    let Some(mut misfits) = misfits.filter(|_| sstate.rk_stage == RkStage::First) else {
        return;
    };
    let sum = |x| comm.as_deref().map_or(x, |comm| comm.all_reduce_sum_f64(x));
    let first = misfits.finish_step(sstate.step, sum);
    if first && comm.as_deref().is_none_or(|comm| comm.rank() == 0) {
        eprintln!(
            "warning: in step {} the prescribed inflow does not fit the gas inside: {}. This is normal at \
             the start of a run and printed once. Call inflow_misfit_summary after the last step to see \
             whether it ended",
            sstate.step,
            misfit_faces(&misfits)
        );
    }
}

fn misfit_faces(misfits: &InflowMisfits) -> String {
    format!(
        "{} of {} inflow faces have gas at rest or running out and {} are choked",
        misfits.stopped, misfits.faces, misfits.choked
    )
}

/// Last step in which the prescribed inflow did not fit the gas inside, or `None` if it always did.
///
/// `App::start` prints it at the end of the run. A program that loops over `App::run` must call it after
/// the last step.
pub fn inflow_misfit_summary(app: &App) -> Option<String> {
    let misfits = app.get_resource_ref::<InflowMisfits>()?;
    let last = misfits.last_step?;
    let step = app.get_resource_ref::<SolverState>()?.step;
    let end = if last == step {
        format!(
            ": in the last step {}. The prescribed inflow does not fit the flow at these faces",
            misfit_faces(&misfits)
        )
    } else {
        String::new()
    };
    Some(format!(
        "the prescribed inflow did not fit the gas inside in {} of {step} steps, last in step {last}{end}",
        misfits.steps
    ))
}

/// `Setup`: CFL-limited global timestep. Computed once per full step (on the
/// first substage) over owned cells, then min-reduced across ranks.
///
/// Structured, reading per-axis spacing straight off the mesh. Its inviscid part
/// is [`inviscid_lambda`] and its diffusive part (when `SolverConfig::viscous`)
/// is [`diffusive_lambda`], both with `h_i = spacing(i, ..)` — the same two
/// estimates [`cfl_generic_system`] evaluates from face geometry, which is why a
/// forest run and a structured run take the same step on the same geometry.
///
/// # Panics
/// On every rank, if an owned fluid cell has a non-finite or non-positive state,
/// unless [`record_unusable_states`] was called.
// Nine arguments, none of which can be grouped: every one is a resource the
// GRASS scheduler injects *by type*, so a struct wrapper would simply not be
// injectable. Same situation as `field_efvm_steady::local_time_step_system`. The three
// `Option<Res<_>>` are what let one CFL system serve both an inviscid app, which
// registers no transport resources at all, and a viscous one.
#[allow(clippy::too_many_arguments)]
pub fn cfl_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return; // dt is held constant across a step's substages
    }
    if let Some(dt) = config.fixed_dt {
        let eos: &dyn Eos = &*eos.0;
        sstate.set_fixed_step(dt, eos, &*comm.0, || {
            let state = reg.expect::<CfdState>("CfdState not registered");
            let mask = reg.get::<SolidMask>();
            let [ni, nj, nk] = mesh.dims();
            let (mesh, mask) = (&*mesh, mask.as_deref());
            // Memory order is faster; the order of the CFL scan below names the same cell.
            let rows = (0..nk).flat_map(|k| (0..nj).map(move |j| (j, k)));
            let cells = rows.flat_map(|(j, k)| (0..ni).map(move |i| mesh.idx(i, j, k)));
            first_unusable(cells, mesh, &state.u, mask, eos)?;
            let columns = (0..ni).flat_map(|i| (0..nj).map(move |j| (i, j)));
            let cells = columns.flat_map(|(i, j)| (0..nk).map(move |k| mesh.idx(i, j, k)));
            first_unusable(cells, mesh, &state.u, mask, eos)
        });
        return;
    }

    let state = reg.expect::<CfdState>("CfdState not registered");
    let eddy = reg.get::<EddyViscosity>();
    let prt = pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR);
    let eos: &dyn Eos = &*eos.0;
    let pr_fallback = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
    let model = match transport.as_deref() {
        Some(t) => *t,
        None => TransportModel::from_resources(*visc, pr_fallback),
    };
    let [ni, nj, nk] = mesh.dims();
    let mask = reg.get::<SolidMask>();
    let mut scan = CflScan::default();
    for i in 0..ni {
        let dx = mesh.spacing(0, i);
        for j in 0..nj {
            let dy = mesh.spacing(1, j);
            for k in 0..nk {
                let dz = mesh.spacing(2, k);
                let c = mesh.idx(i, j, k);
                let u = &state.u[c];
                let vel = u.velocity();
                let a = eos.sound_speed(u);
                let mut lambda = inviscid_lambda(vel, a, [dx, dy, dz]);
                if config.viscous && a > 0.0 {
                    // The one diffusive rate: viscous AND Fourier conduction.
                    // See `diffusive_lambda` for the derivation and its
                    // primary-source equation numbers.
                    let eddy = eddy.as_deref().map(|ev| (ev.mu_t[c], prt));
                    lambda += cell_diffusive_lambda(u, eos, &model, eddy, [dx, dy, dz]);
                }
                let solid = mask.as_ref().is_some_and(|m| m.solid[c]);
                scan.add(u, a, lambda, solid, || mesh.cell_centroid(c));
            }
        }
    }
    scan.set_time_step(config.cfl, eos, &*comm.0, &mut sstate);
}

/// `PostSetup` (one-shot): fill every cell's conserved state from the initial-
/// condition closure. Runs after FIELD's field resize (which is in `Setup`).
fn init_state_system<M: FvMesh>(mesh: Res<M>, reg: Res<FieldRegistry>, init: Res<InitState>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mesh.n_cells_total() {
        state.u[c] = (init.0)(mesh.cell_centroid(c));
    }
}

// ─── Plugins ─────────────────────────────────────────────────────────────────

/// Registers [`CfdState`] and initializes it from a closure on the cell centroid.
pub struct CfdStatePlugin {
    init: Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>,
}

impl CfdStatePlugin {
    pub fn new(init: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static) -> Self {
        Self { init: Arc::new(init) }
    }
    /// Construct from an already-shared init closure (used by the bundle).
    pub fn from_arc(init: Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>) -> Self {
        Self { init }
    }
}

impl Plugin for CfdStatePlugin {
    fn build(&self, app: &mut App) {
        field_core::register_field_data!(app, CfdState::default());
        app.add_resource(InitState(self.init.clone()));
        app.add_setup_system(init_state_system::<field_core::UniformMesh>, ScheduleSetupSet::PostSetup);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["field_efvm_state"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "mesh"]
    }
}

/// Adds the [`EosResource`] (calorically-perfect air by default).
pub struct IdealGasPlugin;

impl Plugin for IdealGasPlugin {
    fn build(&self, app: &mut App) {
        let gas = IdealGas::air();
        app.add_resource(gas); // concrete, kept for backward-compatible callers
        app.add_resource(EosResource(Arc::new(gas))); // dyn, for flux / viscous / boundary
        // Default transport = air's Sutherland μ(T). A case that targets a chosen
        // Reynolds number overrides this with `Viscosity::Constant(μ)` after adding
        // the gas plugin (add_resource replaces by type).
        app.add_resource(Viscosity::default());
        // Default conduction strength = air's Pr = 0.72, the value
        // `thermal_conductivity` hard-coded before this resource existed, so
        // adding it changes no pre-existing case. Override it after the gas
        // plugin (`add_resource` replaces by type) to run another gas.
        app.add_resource(Prandtl::default());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["eos"]
    }
}

/// Adds a thermally perfect gas [`EosResource`] (temperature-dependent `c_p(T)`,
/// `h(T)` from NASA-9 polynomials) alongside the default transport resources
/// ([`Viscosity::Sutherland`] and [`Prandtl::AIR`]).
///
/// Drop-in replacement for [`IdealGasPlugin`] — provides the same `"eos"`
/// capability, so `SolverPlugin`, `FluxPlugin`, `MusclPlugin`, `viscous_system`,
/// `cfl_system`, `PositivityTripwirePlugin`, `IsothermalWall`, and IBM heat
/// flux diagnostics all operate on the thermally perfect EOS automatically.
pub struct ThermallyPerfectGasPlugin {
    gas: ThermallyPerfectGas,
}

impl ThermallyPerfectGasPlugin {
    /// Frozen-composition thermally perfect air (NASA/TP-2002-211556, p. 284).
    pub fn air() -> Self {
        Self {
            gas: ThermallyPerfectGas::air(),
        }
    }

    /// Custom thermally perfect gas from user-supplied NASA-9 intervals.
    pub fn new(gas: ThermallyPerfectGas) -> Self {
        Self { gas }
    }
}

impl Plugin for ThermallyPerfectGasPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(EosResource(Arc::new(self.gas.clone())));
        app.add_resource(Viscosity::default());
        app.add_resource(Prandtl::default());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["eos"]
    }
}

/// Adds the NASA RP-1181 equilibrium-air [`EosResource`]
/// ([`EquilibriumAir`]: Srinivasan, Tannehill & Weilmuenster 1987) alongside
/// the default transport resources ([`Viscosity::Sutherland`] and
/// [`Prandtl::AIR`]).
///
/// Drop-in replacement for [`IdealGasPlugin`] and [`ThermallyPerfectGasPlugin`]
/// — provides the same `"eos"` capability, so `SolverPlugin`, `FluxPlugin`,
/// `MusclPlugin`, `viscous_system`, `cfl_system`, `PositivityTripwirePlugin`,
/// `IsothermalWall`, and `field_efvm_diag::wall_flux` all operate on equilibrium air
/// automatically.
#[derive(Debug, Clone, Copy, Default)]
pub struct EquilibriumAirPlugin;

impl EquilibriumAirPlugin {
    /// Equilibrium air (NASA RP-1181, Tables A1–A6).
    pub fn air() -> Self {
        Self
    }
}

impl Plugin for EquilibriumAirPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(EosResource(Arc::new(EquilibriumAir::air())));
        app.add_resource(Viscosity::default());
        app.add_resource(Prandtl::default());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["eos"]
    }
}

/// Adds the [`RiemannFluxResource`] and the generic 1st-order inviscid sweep.
/// Defaults to Rusanov; `.hllc()` selects HLLC.
///
/// Generic over the mesh, defaulting to `UniformMesh` so `FluxPlugin::rusanov()`
/// is unchanged; a forest app uses `FluxPlugin::<ForestMesh>::rusanov()`.
pub struct FluxPlugin<M: FvMesh = field_core::UniformMesh> {
    flux: Arc<dyn RiemannFlux>,
    _marker: PhantomData<fn() -> M>,
}

impl<M: FvMesh> Default for FluxPlugin<M> {
    fn default() -> Self {
        Self::rusanov()
    }
}

impl<M: FvMesh> FluxPlugin<M> {
    pub fn rusanov() -> Self {
        Self { flux: Arc::new(field_efvm_riemann::Rusanov), _marker: PhantomData }
    }
    pub fn hllc() -> Self {
        Self { flux: Arc::new(field_efvm_riemann::Hllc), _marker: PhantomData }
    }
    /// AUSM+-up (Liou, *JCP* 214:137-170, 2006) with Liou's cut-off Mach number
    /// `m_co` — for an external flow, the free-stream Mach number. `m_co = 1`
    /// is the AUSM+ limit (`f_a = 1`); a smaller value turns on the low-Mach
    /// rescaling of the pressure/velocity diffusion terms.
    ///
    /// # Panics
    /// If `m_co` is outside `(0, 1]` — see [`field_efvm_riemann::AusmPlusUp`].
    pub fn ausm_plus_up(m_co: f64) -> Self {
        Self {
            flux: Arc::new(field_efvm_riemann::AusmPlusUp::with_cutoff_mach(m_co)),
            _marker: PhantomData,
        }
    }
    /// AUSM+-up with both of its options set explicitly: Liou's cut-off Mach
    /// number `m_co` and the interface speed of sound `a_1/2`
    /// (Liou 2006 Sec. 2.3, Eqs. 28-30 -- see
    /// [`field_efvm_riemann::InterfaceSoundSpeed`]).
    ///
    /// [`FluxPlugin::ausm_plus_up`] is this with
    /// `field_efvm_riemann::InterfaceSoundSpeed::ArithmeticMean`, which is the default
    /// and what every result committed before 2026-12-05 was produced with.
    ///
    /// # Panics
    /// If `m_co` is outside `(0, 1]`.
    pub fn ausm_plus_up_with(
        m_co: f64,
        sound_speed: field_efvm_riemann::InterfaceSoundSpeed,
    ) -> Self {
        Self {
            flux: Arc::new(
                field_efvm_riemann::AusmPlusUp::with_cutoff_mach(m_co).with_sound_speed(sound_speed),
            ),
            _marker: PhantomData,
        }
    }
}

impl<M: FvMesh> Plugin for FluxPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(RiemannFluxResource(self.flux.clone()));
        // The generic (mesh-agnostic) inviscid sweep. The fast path is the
        // alternative `FastFluxPlugin`.
        app.add_update_system(flux_system::<M>, MeshScheduleSet::Flux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

/// Alternative to [`FluxPlugin`]: 2nd-order **MUSCL** reconstruction. Registers
/// the slope buffer ([`MusclSlopes`]), the slope [`SlopeLimiter`], the limited
/// slope pass, and the reconstructing flux, both in `Flux`. Generic over the
/// [`CartesianMesh`], so the same plugin serves the uniform grid and the p4est forest. Use *instead of*
/// [`FluxPlugin`]. The limiter defaults to [`SlopeLimiter::Minmod`]; select
/// another with [`with_limiter`](MusclPlugin::with_limiter).
pub struct MusclPlugin<M: CartesianMesh> {
    flux: Arc<dyn RiemannFlux>,
    limiter: SlopeLimiter,
    recon: ReconstructionConfig,
    guard: bool,
    /// Register the generalised pass even for a default (legacy) config. Set
    /// only by `reconstruct`'s own tests, whose whole subject is that the two
    /// paths agree bitwise; a production caller has no reason to ask for the
    /// generalisation of a scheme it can have verbatim.
    force_general: bool,
    _marker: PhantomData<fn() -> M>,
}

impl<M: CartesianMesh> MusclPlugin<M> {
    pub fn rusanov() -> Self {
        Self {
            flux: Arc::new(field_efvm_riemann::Rusanov),
            limiter: SlopeLimiter::default(),
            recon: ReconstructionConfig::default(),
            guard: false,
            force_general: false,
            _marker: PhantomData,
        }
    }
    pub fn hllc() -> Self {
        Self {
            flux: Arc::new(field_efvm_riemann::Hllc),
            limiter: SlopeLimiter::default(),
            recon: ReconstructionConfig::default(),
            guard: false,
            force_general: false,
            _marker: PhantomData,
        }
    }
    /// MUSCL reconstruction on top of AUSM+-up (Liou 2006). `m_co` is Liou's
    /// cut-off Mach number; see [`FluxPlugin::ausm_plus_up`].
    pub fn ausm_plus_up(m_co: f64) -> Self {
        Self {
            flux: Arc::new(field_efvm_riemann::AusmPlusUp::with_cutoff_mach(m_co)),
            limiter: SlopeLimiter::default(),
            recon: ReconstructionConfig::default(),
            guard: false,
            force_general: false,
            _marker: PhantomData,
        }
    }
    /// Select the slope limiter (default [`SlopeLimiter::Minmod`]). Use
    /// [`SlopeLimiter::MonotonizedCentral`] for full 2nd-order accuracy on smooth
    /// flow.
    pub fn with_limiter(mut self, limiter: SlopeLimiter) -> Self {
        self.limiter = limiter;
        self
    }
    /// Select the reconstruction **variables** and the positivity slope clip.
    ///
    /// The default is conserved variables with the clip. See [`reconstruct`].
    pub fn with_reconstruction(mut self, recon: ReconstructionConfig) -> Self {
        self.recon = recon;
        self
    }
    /// Limit the slopes with [`slope_positivity_guard_system`]. Needs
    /// [`ReconstructionConfig::unlimited`]; the default clip makes it unnecessary. Its counters
    /// are in [`SlopeGuardStats`].
    pub fn with_slope_guard(mut self) -> Self {
        self.guard = true;
        self
    }
    /// Test hook: take the generalised path even for a legacy config.
    #[cfg(test)]
    pub(crate) fn force_generalised_path(mut self) -> Self {
        self.force_general = true;
        self
    }
}

impl<M: CartesianMesh> Plugin for MusclPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(RiemannFluxResource(self.flux.clone()));
        app.add_resource(self.limiter);
        if self.force_general {
            app.add_plugins(reconstruct::ReconPlugin::<M> { cfg: self.recon, _marker: PhantomData });
        } else {
            muscl_systems::<M>(app, self.recon, self.guard);
        }
    }
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

/// Adds the slope pass and the MUSCL sweep for `recon`, as every second-order flux plugin does.
///
/// Both run in `Flux`, one after the other. The slopes read the cells of immersed walls, which
/// are written in `PreFlux`, so they see those of the same Runge-Kutta stage whatever the order
/// of the plugins.
///
/// The environment variables of [`ReconstructionConfig::with_env_override`] act here.
/// The caller adds the [`SlopeLimiter`] and the [`RiemannFluxResource`].
pub fn add_muscl_systems<M: CartesianMesh>(app: &mut App, recon: ReconstructionConfig) {
    muscl_systems::<M>(app, recon, false);
}

/// [`add_muscl_systems`] with [`slope_positivity_guard_system`] between the slopes and the flux.
///
/// # Panics
/// If `recon` is not [`ReconstructionConfig::unlimited`]: its clip limits the slopes already.
pub fn add_guarded_muscl_systems<M: CartesianMesh>(app: &mut App, recon: ReconstructionConfig) {
    muscl_systems::<M>(app, recon, true);
}

fn muscl_systems<M: CartesianMesh>(app: &mut App, recon: ReconstructionConfig, guard: bool) {
    let recon = recon.with_env_override();
    if recon.is_legacy() {
        app.add_resource(MusclSlopes::default());
        app.add_resource(positivity::SlopesInFlux);
        app.add_update_system(compute_slopes_system::<M>, MeshScheduleSet::Flux);
        if guard {
            app.add_resource(SlopeGuardStats::default());
            app.add_update_system(positivity::guard_slopes_in_flux::<M>, MeshScheduleSet::Flux);
        }
        app.add_update_system(muscl_flux_system::<M>, MeshScheduleSet::Flux);
    } else {
        assert!(
            !guard,
            "the slope guard has nothing to do: PositivityClip limits the slopes already. \
             Remove the guard, or select ReconstructionConfig::unlimited()",
        );
        app.add_plugins(reconstruct::ReconPlugin::<M> { cfg: recon, _marker: PhantomData });
    }
}

/// Alternative to [`FluxPlugin`]: the **structured fast path** for a concrete flux
/// scheme `F` (Rusanov / HLLC). Same physics as `FluxPlugin`, monomorphized + cached.
pub struct FastFluxPlugin<F> {
    scheme: F,
}

impl<F: FluxScheme + Clone + Send + Sync + 'static> FastFluxPlugin<F> {
    pub fn new(scheme: F) -> Self {
        Self { scheme }
    }
}

impl<F: FluxScheme + RiemannFlux + Clone + Send + Sync + 'static> Plugin for FastFluxPlugin<F> {
    fn build(&self, app: &mut App) {
        // The flux scheme is also exposed as a `dyn RiemannFlux` resource so the
        // boundary/other consumers that take `RiemannFluxResource` still work.
        app.add_resource(RiemannFluxResource(Arc::new(self.scheme.clone())));
        app.add_resource(self.scheme.clone());
        app.add_resource(SolverScratch::default());
        app.add_update_system(
            flux_fast_system::<field_core::UniformMesh, F>,
            MeshScheduleSet::Flux,
        );
    }
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Adds the [`TimeIntegratorResource`] + [`SolverState`]. Euler by default.
pub struct IntegratorPlugin {
    integrator: Arc<dyn TimeIntegrator>,
}

impl IntegratorPlugin {
    pub fn euler() -> Self {
        Self { integrator: Arc::new(EulerIntegrator) }
    }
    pub fn rk3() -> Self {
        Self { integrator: Arc::new(Rk3Integrator) }
    }
}

impl Plugin for IntegratorPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(TimeIntegratorResource(self.integrator.clone()));
        app.add_resource(SolverState::default());
        app.add_update_system(inflow_misfit_step_system, MeshScheduleSet::PostUpdate);
        app.add_cleanup_with_app(|app: &mut App| {
            let comm = app.get_resource_ref::<CommResource>();
            if comm.is_none_or(|comm| comm.rank() == 0) {
                if let Some(summary) = inflow_misfit_summary(app) {
                    eprintln!("warning: {summary}");
                }
            }
        });
    }
    fn provides(&self) -> Vec<&str> {
        vec!["time_integrator"]
    }
}

/// Wires the inviscid solver systems into [`MeshScheduleSet`], generic over the
/// (structured) mesh type. The phase decomposition that replaces toy-cfd's fused
/// `do_full_step`: CFL in `Setup`, halo in `Halo`, BC in `Boundary`, flux in
/// `Flux`, update in `Update`.
pub struct SolverPlugin<M: StructuredMesh> {
    config: SolverConfig,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> SolverPlugin<M> {
    pub fn new(config: SolverConfig) -> Self {
        Self { config, _marker: PhantomData }
    }
}

impl<M: StructuredMesh> Plugin for SolverPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_update_system(refuse_two_gases, MeshScheduleSet::Setup);
        app.add_update_system(cfl_system::<M>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
        app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
        // The inviscid flux system is registered by the flux plugin (`FluxPlugin`
        // or `FastFluxPlugin`); SolverPlugin only requires `riemann_flux`.
        if self.config.viscous {
            app.add_resource(ViscousScratch::default());
            app.add_update_system(viscous_gas_system, MeshScheduleSet::PreFlux);
            app.add_update_system(seam_gradient_system::<M>, MeshScheduleSet::Flux);
            app.add_update_system(viscous_system::<M>, MeshScheduleSet::Flux);
        }
        app.add_update_system(update_system, MeshScheduleSet::Update);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["solver"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "riemann_flux", "time_integrator", "mesh", "boundary_conditions"]
    }
}

/// **Mesh-generic** inviscid core, bounded only to [`FvMesh`] — the assembly-layer
/// counterpart of [`SolverPlugin`] for meshes that are *not* `StructuredMesh`
/// (octree/forest AMR). It registers everything the generic `FvMesh` path needs:
/// field resize, [`CfdState`] + its initial condition, generic CFL, halo, zero-rhs,
/// and the update. Pair it with a flux plugin (`FluxPlugin::<M>` or
/// `MusclPlugin::<M>`), [`IdealGasPlugin`], [`IntegratorPlugin`], and
/// `BoundaryPlugin::<M>`.
///
/// This is what lets a forest app assemble through plugins instead of hand-wiring
/// systems. (It does **not** add the viscous *operator* or the structured fast
/// path — those require `StructuredMesh` and stay on [`SolverPlugin`]. The
/// generic CFL it adds does carry the diffusive *limit*, so the two paths share
/// one formula; see [`cfl_generic_system`].)
pub struct CfdCorePlugin<M: FvMesh> {
    config: SolverConfig,
    init: Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>,
    _marker: PhantomData<fn() -> M>,
}

impl<M: FvMesh> CfdCorePlugin<M> {
    pub fn new(config: SolverConfig, init: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static) -> Self {
        Self { config, init: Arc::new(init), _marker: PhantomData }
    }
}

impl<M: FvMesh> Plugin for CfdCorePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        field_core::register_field_data!(app, CfdState::default());
        app.add_resource(InitState(self.init.clone()));
        // Size fields to the mesh, then fill the IC, then the per-step systems.
        app.add_setup_system(field_core::resize_fields::<M>, ScheduleSetupSet::Setup);
        app.add_setup_system(init_state_system::<M>, ScheduleSetupSet::PostSetup);
        app.add_update_system(refuse_two_gases, MeshScheduleSet::Setup);
        app.add_update_system(cfl_generic_system::<M>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
        app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["field_efvm_state", "solver"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "mesh", "eos", "riemann_flux", "time_integrator", "boundary_conditions"]
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod viscous_tests;

#[cfg(test)]
mod axisym_viscous_tests;
