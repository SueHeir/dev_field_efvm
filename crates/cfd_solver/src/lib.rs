//! The solver heart: RHS assembly over `FvMesh` faces, time integration, CFL
//! timestep, and the GRASS plugins that wire them into [`MeshScheduleSet`].
//!
//! This is the dev_field_efvm analog of DIRT's `dirt_granular` — the crate that owns
//! the per-step compute loop. It writes **no** mesh, storage, or halo *plumbing*:
//! it reads the registered [`CfdState`], iterates the substrate's faces, and lets
//! `field_core` move ghosts. It does *call* the substrate's exchange a second
//! time, for the viscous gradient tensor ([`ViscousGradients`]), because that
//! tensor can only be formed after the state halo has landed — but the plan, the
//! packing and the transport are all FIELD's. The inviscid flux loop is generic over any
//! [`FvMesh`], and so is the CFL estimate: [`inviscid_lambda`] is the single
//! signal-speed formula, evaluated from per-axis spacing by [`cfl_system`] and
//! from face geometry by [`cfl_generic_system`]. Only the *viscous* CFL term
//! still needs [`StructuredMesh`].

use std::marker::PhantomData;
use std::sync::Arc;

use cfd_eos::{thermal_conductivity, Eos, EosResource, IdealGas, Viscosity};
use cfd_riemann::{FluxScheme, RiemannFlux};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_core::{
    halo_exchange_forward_all, CartesianMesh, FieldRegistry, FvMesh, MeshScheduleSet,
    StructuredMesh, Vec3,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

mod integrate;
pub use integrate::{
    EulerIntegrator, Rk3Integrator, RkStage, SubstepResult, TimeIntegrator, TimeIntegratorResource,
};

pub mod positivity;
pub use positivity::{
    positivity_tripwire_system, reported_velocity, scan_positivity, PositivityScan,
    PositivityTripwire, PositivityTripwirePlugin, Violation,
};

mod time_target;
pub use time_target::{
    advance_to_time_target, advance_to_time_target_with, substeps_per_step, time_target_reached,
    time_target_system, TimeTarget, TimeTargetPlugin,
};

pub mod diagnostics;
pub use diagnostics::{
    count_cells_beyond, max_rel_drift, owned_cells, rho_stats, total_mass, totals, RhoStats,
};

// ─── Resources ───────────────────────────────────────────────────────────────
// `EosResource` lives in `cfd_eos` (shared with `cfd_boundary`).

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
    /// CFL number (used when `fixed_dt` is `None`).
    pub cfl: f64,
    /// Override the CFL-computed timestep with a fixed value.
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
}

impl Default for SolverState {
    fn default() -> Self {
        Self { dt: 0.0, time: 0.0, step: 0, rk_stage: RkStage::First }
    }
}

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
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;

    mesh.for_each_face(&mut |f| {
        let u_owner = state.u[f.owner];
        let u_other = state.u[f.other];
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let fn_ = flux.flux_normal(&u_owner, &u_other, eos, nhat);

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

/// Per-(local)-cell limited slopes Δ in conserved variables, one per axis. A
/// face reconstructs `u_face = u_cell ± 0.5·Δ[axis]` (the half-cell extrapolation;
/// the cell size cancels in this uniform-stencil form). Recomputed every RK
/// substep by [`compute_slopes_system`].
///
/// **Accuracy caveat at refinement seams:** the slopes are built from
/// neighbour *cell-means* treated as one cell-width apart. Across a 2:1 coarse/
/// fine interface that spacing is not uniform, so the reconstruction is only
/// formally 2nd-order on uniform-spaced stencils; at a coarse/fine seam it
/// degrades toward 1st-order (still bounded by the limiter — stable, just less
/// accurate). A distance-weighted slope would recover full order there.
///
/// **Measured, and not reproduced:** `examples/bench_amr_interface_order` ran a
/// four-rung ladder on a `field_p4est` forest carrying one planar 2:1 seam normal
/// to the flow, with a smooth exact entropy wave crossing it, against uniform-fine
/// and uniform-coarse controls and with reconstruction off. With the
/// monotonized-central limiter the fitted L1 order at the interface was **1.942**
/// versus 1.867 / 1.904 for the two uniform controls, and the L∞ in a band about
/// the seam — taken with the feature sitting ON the seam — converged at 1.563
/// versus 1.535 / 1.635 uniform. **No order loss was measurable in that geometry,
/// globally or locally.** The caveat above is therefore unconfirmed where it has
/// now been looked for; it is kept because that benchmark covers only one seam
/// orientation and a quasi-1D feature (see its README §6), which are exactly the
/// cases where it might still hold.
#[derive(Default)]
pub struct MusclSlopes(pub Vec<[ConsVar; 3]>);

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

/// Apply `limiter` to the forward/backward differences of every conserved
/// component. Limiting on *conserved* (not characteristic) variables — the usual
/// robust heuristic — so it is strictly TVD only for scalar advection; on the
/// Euler system it can mildly smear contacts near strong shocks.
#[inline]
fn limited_slope_cons(fwd: ConsVar, bwd: ConsVar, limiter: SlopeLimiter) -> ConsVar {
    let lim: fn(f64, f64) -> f64 = match limiter {
        SlopeLimiter::Minmod => minmod,
        SlopeLimiter::MonotonizedCentral => monotonized_central,
    };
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

/// `PreFlux` (after boundary ghosts are filled): minmod-limited central-difference
/// slopes per cell, in conserved variables. When an axis is missing a neighbour
/// (a non-local cross-rank side), only **that axis** falls back to first order;
/// the other axes keep their slopes (toy-cfd zeroed all three — this is tighter
/// and recovers 2nd-order in the partition-interior directions).
pub fn compute_slopes_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    limiter: Res<SlopeLimiter>,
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

    for c in 0..n {
        if !mesh.is_local_cell(c) {
            slopes.0[c] = [ConsVar::ZERO; 3];
            continue;
        }
        let u_self = state.u[c];
        let mut s = [ConsVar::ZERO; 3];
        for (axis, slot) in s.iter_mut().enumerate() {
            let pos = neighbor_mean(mesh.axis_neighbors(c, axis, true), &state.u);
            let neg = neighbor_mean(mesh.axis_neighbors(c, axis, false), &state.u);
            // Missing a neighbour on this axis ⇒ stay 1st-order on this axis only
            // (slot keeps its zero); the other axes are unaffected.
            if let (Some(up), Some(un)) = (pos, neg) {
                *slot = limited_slope_cons(up - u_self, u_self - un, limiter);
            }
        }
        slopes.0[c] = s;
    }
}

/// Reconstruct a cell's conserved state at `face_centroid` from its limited
/// slopes (half-cell extrapolation, geometry-signed per axis).
#[inline]
fn reconstruct_to_face(u_self: ConsVar, slope: &[ConsVar; 3], face_centroid: Vec3, cc: Vec3) -> ConsVar {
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

/// `Flux`: the **MUSCL** inviscid sweep. Identical conservative two-sided scatter
/// as [`flux_system`], but each face's left/right states are reconstructed to the
/// face by half-cell extrapolation of the limited slopes — 2nd-order accurate and
/// far steadier across coarse/fine interfaces than the 1st-order flux. Cells
/// without slopes (boundary/halo ghosts) fall back to their cell-centre value.
pub fn muscl_flux_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    slopes: Res<MusclSlopes>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let slopes = &slopes.0;

    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];

        // Physical-boundary faces stay 1st-order: the wall ghost is a reflection
        // of the cell-*centre* state, so reconstructing the owner there would
        // break the symmetry that zeroes the wall mass flux (and lose strict
        // conservation in a closed box). Interior faces get full MUSCL.
        let interior = f.patch.is_none();
        let u_l = if interior {
            reconstruct_to_face(state.u[f.owner], &slopes[f.owner], f.centroid, mesh.cell_centroid(f.owner))
        } else {
            state.u[f.owner]
        };
        // Reconstruct the other side only if it is a real local leaf with slopes;
        // boundary/halo ghosts use their BC-filled cell value (`is_local_cell` is
        // the packing-agnostic test — ForestMesh ghosts sit at index ≥ n_local,
        // UniformMesh ghosts sit in the padded raw band).
        let u_r = if interior && mesh.is_local_cell(f.other) {
            reconstruct_to_face(state.u[f.other], &slopes[f.other], f.centroid, mesh.cell_centroid(f.other))
        } else {
            state.u[f.other]
        };

        let fn_ = flux.flux_normal(&u_l, &u_r, eos, nhat);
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
/// **Serial only.** This sweep decides boundary vs. interior faces by *index*
/// edge (`i == 0`, `i+1 < ni`), not by cell *ownership*. Under MPI a subdomain
/// edge `i == 0` is a halo face, not a physical boundary — so this would compute
/// wrong fluxes at every rank boundary. Use the ownership-guarded `flux_system`
/// under MPI. The `debug_assert` below fails loudly if it is ever wired into a
/// decomposed run.
pub fn flux_fast_system<M: StructuredMesh, F: FluxScheme + Send + Sync + 'static>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    scheme: Res<F>,
    mut scratch: ResMut<SolverScratch>,
) {
    debug_assert!(
        mesh.halo_plan().is_serial(),
        "flux_fast_system is serial-only (index-edge boundary test); use flux_system under MPI",
    );
    let eos: &dyn Eos = &*eos.0;
    let scheme = &*scheme;
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let n = mesh.n_cells_total();
    scratch.refresh(&state.u, eos, n);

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
                    let f = cached_flux(scheme, &state.u, &scratch, owner, hi, eos, dir);
                    state.rhs[owner] -= f * inv;
                    if hi_interior {
                        state.rhs[hi] += f * (area / mesh.cell_volume(hi));
                    }
                    // −axis face at the low edge: outward normal flips, owner sits on
                    // the + side ⇒ contribution is +flux(ghost, owner).
                    if at_lo {
                        let fb = cached_flux(scheme, &state.u, &scratch, lo, owner, eos, dir);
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
    /// Whether `grad` is populated.
    ///
    /// Populated for every owned fluid cell, plus every ghost cell whose
    /// gradient arrived over the halo (see [`ViscousGradients`] and
    /// [`overlay_ghost_gradients`]) — which is exactly the ghosts that sit
    /// across a *subdomain* boundary, because their owner rank computed a full
    /// centred gradient for them.
    ///
    /// It stays `false` for a ghost across a **physical** boundary, and for a
    /// solid cell. Such a cell has no centred gradient in *any* rank layout —
    /// forming one locally would need its tangential neighbours, which are
    /// corner/edge ghosts, and FIELD's halo moves only the six axis-face slabs
    /// (`field_core::halo` says so explicitly) while
    /// `cfd_boundary::boundary_system` fills only the ghost across a physical
    /// boundary *face*. A face with such a cell on one side takes its tangential
    /// gradient one-sided from the fluid cell, identically at every rank count.
    pub has_grad: bool,
}

/// Per-cell velocity-gradient tensor, **halo-exchanged** so a ghost cell across
/// a subdomain boundary carries the same centred gradient its owner computed.
///
/// This is what makes [`assemble_viscous`] bitwise rank-count invariant. The
/// tangential columns of `∇u` at a face are the mean of the two adjacent cells'
/// centred gradients; before this field existed a ghost had none, so a
/// subdomain-boundary face silently fell back to a one-sided tangential
/// gradient and the tangential stress differed by `O(h)` between rank layouts.
/// Exchanging the gradient *tensor* closes that with the halo FIELD already
/// has — the six axis-face slabs — instead of needing the 26-neighbour halo a
/// locally-formed ghost gradient would require.
///
/// # Why a resource and not a registered [`FieldRegistry`] field
/// The gradient depends on the halo-exchanged conserved state, so it can only be
/// computed *after* `MeshScheduleSet::Halo` — it therefore cannot ride along in
/// the registry's one `halo_exchange_forward_all` pass, and registering it there
/// would triple the everyday halo volume (10 f64/cell on top of `CfdState`'s 5)
/// to move a tensor one phase too early. It lives as a plain resource that
/// *implements* [`field_core::FieldData`], and [`viscous_gradient_system`] moves
/// it with a second, targeted [`field_core::halo_exchange_forward`] in `PreFlux`.
#[derive(field_core::FieldData, Default)]
pub struct ViscousGradients {
    /// Row-major `∂u_i/∂x_j` as `grad[3*i + j]`.
    #[forward]
    pub grad: Vec<[f64; 9]>,
    /// Whether this cell's `grad` entry was computed (owned fluid cells) or
    /// received from its owner (subdomain ghosts).
    #[forward]
    pub has_grad: Vec<bool>,
}

impl ViscousGradients {
    /// Size both columns to `n` cells and clear them. Called once per assembly,
    /// so a plan change or a resize can never leave a stale tensor behind.
    pub fn reset(&mut self, n: usize) {
        self.grad.clear();
        self.grad.resize(n, [0.0; 9]);
        self.has_grad.clear();
        self.has_grad.resize(n, false);
    }

    /// Cell `c`'s gradient as a `[[f64; 3]; 3]`, or `None` if it has none.
    #[inline]
    pub fn tensor(&self, c: usize) -> Option<[[f64; 3]; 3]> {
        if !self.has_grad[c] {
            return None;
        }
        let g = &self.grad[c];
        Some([[g[0], g[1], g[2]], [g[3], g[4], g[5]], [g[6], g[7], g[8]]])
    }

    /// Store cell `c`'s gradient.
    #[inline]
    pub fn set_tensor(&mut self, c: usize, g: [[f64; 3]; 3]) {
        self.grad[c] = [
            g[0][0], g[0][1], g[0][2], g[1][0], g[1][1], g[1][2], g[2][0], g[2][1], g[2][2],
        ];
        self.has_grad[c] = true;
    }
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

/// The state a *solid* neighbour contributes to `asker`'s face: no-slip `u = 0`
/// and adiabatic `T = T_asker` (so the face carries no conductive flux), with no
/// centred gradient of its own. Any other neighbour contributes itself.
#[inline]
pub fn viscous_neighbour(
    asker: &ViscousCellState,
    neighbour: &ViscousCellState,
    neighbour_is_solid: bool,
) -> ViscousCellState {
    if neighbour_is_solid {
        ViscousCellState {
            vel: [0.0; 3],
            t: asker.t,
            mu: asker.mu,
            kappa: asker.kappa,
            grad: [[0.0; 3]; 3],
            has_grad: false,
        }
    } else {
        *neighbour
    }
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
/// # Rank-count invariance
/// The *tangential* columns of `∇u` at a face are averaged from the two adjacent
/// cells' centred gradients. `grads` supplies the ghost half of that average:
/// pass `Some` of a [`ViscousGradients`] that [`viscous_gradient_system`] has
/// filled and halo-exchanged, and every ghost across a *subdomain* boundary
/// carries the same centred gradient its owner rank computed, so the face takes
/// the same two-sided average a serial run takes. The exchange needs only the
/// six axis-face slabs FIELD already moves, not the 26-neighbour halo a
/// locally-formed ghost gradient would require.
///
/// Measured on `examples/bench_viscous_ranks` (3-D Taylor–Green in a slip-wall
/// box, `32³` cells, live mixed derivatives, decomposed `[2,1,1]` / `[2,2,1]` /
/// `[2,2,2]`, so at 8 ranks every axis carries a seam): the owned-cell viscous
/// RHS is **bitwise identical** at 1, 2, 4 and 8 ranks — max |Δ| exactly `0.0`,
/// 163 840 of 163 840 conserved components the same `f64` as the serial run.
/// The tolerance was stated as zero before the run, not fitted after it.
/// Suppressing only the gradient exchange moves the same comparison to
/// `3.275362e-04`, nine orders higher on identical inputs; that negative control
/// is what makes the zero mean something.
///
/// Pass `None` to assemble from locally-formed gradients only. That is the
/// serial semantics and is what the `viscous_tests` unit tests use; under MPI it
/// reproduces the pre-2026-12-05 one-sided fallback and is *not* rank-count
/// invariant.
///
/// # It also closes a *serial* conservation defect, at a periodic seam
/// A periodic ghost arrives through the mesh's **halo plan** (FIELD's self-owned
/// periodic blocks), not through `cfd_boundary::boundary_system`, so `grads`
/// fills it on one rank exactly as it fills a subdomain ghost on many. That
/// matters more than reproducibility: `examples/bench_viscous_periodic_shear`
/// measured the one-sided fallback breaking **total-energy conservation** on a
/// triply periodic box at `O(h)`, on a single rank — the earlier version of this
/// rustdoc claimed "the conservation property is unaffected", and that claim was
/// wrong. Re-measured 2026-12-05 on elizabeth-hpc with that benchmark's own
/// reproducer (`--mode shear --n 16 --steps 160`, 1 rank, `μ = 0.75 Pa·s`),
/// unchanged on both trees: relative energy drift
/// **`8.868159e-08` before this change → `8.592547e-15` after**, against that
/// benchmark's declared band of `5.5347e-12`, i.e. from a seven-decade FAIL to
/// the `9.050816e-15` round-off floor its own inviscid control reports. The
/// inviscid control is bit-identical in every digit on both trees, so the change
/// is inert where `viscous = false`.
///
/// One thing that measurement does *not* say: that benchmark's `--mode seam`
/// probe still reports the two-sided mismatch (worst `1.19e-1` relative), and
/// correctly so — it calls [`viscous_cell_states`] directly and never sees an
/// exchanged store, which is the `grads = None` path above. The fix lives in the
/// scheduled path ([`viscous_gradient_system`] then this function with `Some`),
/// not in the locally-formed gradients that probe inspects.
pub fn assemble_viscous<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    gas: &IdealGas,
    visc: &Viscosity,
    grads: Option<&ViscousGradients>,
) {
    let mut cells = viscous_cell_states(mesh, &state.u, mask, gas, visc);
    if let Some(g) = grads {
        overlay_ghost_gradients(mesh, &mut cells, g);
    }
    let coord = axis_centre_coords(mesh);
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);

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
                    let s_lo = viscous_neighbour(&sc, &cells[c_lo], is_solid(c_lo));
                    let s_hi = viscous_neighbour(&sc, &cells[c_hi], is_solid(c_hi));

                    let r = raw[axis];
                    let h_lo = coord[axis][r] - coord[axis][r - 1];
                    let h_hi = coord[axis][r + 1] - coord[axis][r];
                    let f_lo = viscous_face_flux(axis, &s_lo, &sc, h_lo);
                    let f_hi = viscous_face_flux(axis, &sc, &s_hi, h_hi);

                    // Divide by the **cell thickness**: that is what makes
                    // Σ_c V_c RHS_c telescope to the boundary flux.
                    let inv_w = 1.0 / mesh.spacing(axis, interior[axis]);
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
pub fn viscous_cell_states<M: StructuredMesh>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    gas: &IdealGas,
    visc: &Viscosity,
) -> Vec<ViscousCellState> {
    // Primitive + transport cache. Ghost entries matter (their BC- or halo-filled
    // state supplies the wall/inflow gradients); corner/edge ghost entries are
    // never read — nothing below indexes a diagonal neighbour.
    let mut cells: Vec<ViscousCellState> = u
        .iter()
        .map(|u| {
            let p = gas.cons_to_prim(u);
            let mu = visc.mu(p.t);
            ViscousCellState {
                vel: [p.u, p.v, p.w],
                t: p.t,
                mu,
                kappa: thermal_conductivity(mu, gas.gamma, gas.r_gas),
                grad: [[0.0; 3]; 3],
                has_grad: false,
            }
        })
        .collect();

    // Centred velocity gradients, owned fluid cells only. Shared with the
    // halo-exchanged path so there is exactly one gradient formula in the crate.
    let mut grads = ViscousGradients::default();
    compute_viscous_gradients(mesh, u, mask, &mut grads);
    for (c, cell) in cells.iter_mut().enumerate() {
        if let Some(g) = grads.tensor(c) {
            cell.grad = g;
            cell.has_grad = true;
        }
    }
    cells
}

/// Fill `grads` with the centred velocity gradient `∂u_i/∂x_j` of every **owned
/// fluid** cell, clearing every other cell (ghosts and solids).
///
/// This is the *only* gradient formula in the crate: [`viscous_cell_states`]
/// calls it for the local half and [`viscous_gradient_system`] calls it for the
/// half that gets halo-exchanged, so the tensor a ghost receives is bit-for-bit
/// the tensor its owner used.
///
/// Every owned cell's six axis neighbours are either owned or sit in an
/// axis-face halo slab, so this is exact on every rank — and because the cell
/// centres come from the mesh's global offset, the result for a given global
/// cell is bitwise independent of the rank layout.
pub fn compute_viscous_gradients<M: StructuredMesh>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    grads: &mut ViscousGradients,
) {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let coord = axis_centre_coords(mesh);
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    grads.reset(u.len());

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                let mut grad = [[0.0f64; 3]; 3];
                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    let span = coord[axis][raw[axis] + 1] - coord[axis][raw[axis] - 1];
                    for (m, grad_m) in grad.iter_mut().enumerate() {
                        // A solid neighbour is a no-slip wall: u = 0.
                        let v_lo = if is_solid(c_lo) { 0.0 } else { u[c_lo].velocity()[m] };
                        let v_hi = if is_solid(c_hi) { 0.0 } else { u[c_hi].velocity()[m] };
                        grad_m[axis] = (v_hi - v_lo) / span;
                    }
                }
                grads.set_tensor(c, grad);
            }
        }
    }
}

/// Copy halo-received gradients onto the **ghost** entries of `cells`.
///
/// Owned entries are left alone: `compute_viscous_gradients` already gave them
/// the identical tensor, and overwriting them would make the result depend on
/// whether an exchange had run. A ghost whose `has_grad` is still `false` — one
/// across a physical boundary — is also left alone, so that face keeps the
/// one-sided tangential gradient it has in every rank layout.
///
/// **Known cost.** Leaving owned entries alone means the owned-cell gradients
/// are formed twice per RK substage: once in [`viscous_gradient_system`], whose
/// output is what gets exchanged, and again inside [`viscous_cell_states`]. That
/// is deliberate — it makes a stale or mis-sized store physically unable to
/// perturb an owned cell — and it is a performance item, not a correctness one.
/// Reading the owned half straight out of the store would be bit-identical (same
/// function, same inputs) and is left as a follow-up rather than folded into the
/// change that is being gated.
pub fn overlay_ghost_gradients<M: FvMesh>(
    mesh: &M,
    cells: &mut [ViscousCellState],
    grads: &ViscousGradients,
) {
    debug_assert_eq!(cells.len(), grads.has_grad.len(), "gradient store size mismatch");
    for (c, cell) in cells.iter_mut().enumerate() {
        if mesh.is_local_cell(c) {
            continue;
        }
        if let Some(g) = grads.tensor(c) {
            cell.grad = g;
            cell.has_grad = true;
        }
    }
}

/// `PreFlux`: form the cell-centred velocity gradient tensor and halo-exchange
/// it, so the viscous sweep that follows in `Flux` sees a *two-sided* tangential
/// gradient at subdomain-boundary faces, exactly as a serial run does.
///
/// Must run after `MeshScheduleSet::Boundary` — an owned cell next to a physical
/// boundary needs that boundary's ghost velocity — and before `Flux`. `PreFlux`
/// is the only phase that satisfies both, which is why the gradient cannot ride
/// in the registry's single `Halo`-phase exchange (see [`ViscousGradients`]).
///
/// Serial runs take the same path: [`field_core::halo_exchange_forward`] is a
/// no-op on an empty plan, so every ghost keeps `has_grad == false` and the
/// operator's arithmetic is unchanged.
pub fn viscous_gradient_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    mut grads: ResMut<ViscousGradients>,
) {
    let mask = reg.get::<SolidMask>(); // None when no IBM is registered
    {
        let state = reg.expect::<CfdState>("CfdState not registered");
        compute_viscous_gradients(&*mesh, &state.u, mask.as_deref(), &mut grads);
    }
    field_core::halo_exchange_forward(mesh.halo_plan(), &mut *grads, &*comm.0);
}

/// `Flux` (after the inviscid sweep): add the viscous Navier–Stokes terms to the
/// RHS — the stress divergence `∇·τ`, the shear work `∇·(τ·u)` and the Fourier
/// conduction `−∇·q`, all as one conservative face-flux difference.
///
/// Thin `Res<_>` wrapper over [`assemble_viscous`]; see that function and the
/// module notes above it for the discretisation. Wide directional stencil ⇒
/// bounded to [`StructuredMesh`]; reaches into ghost layers with `idx_raw`, so
/// there is no `i==0` special-casing. Transport is the registered [`Viscosity`]
/// plus ideal-gas conduction at `Pr = 0.72`.
pub fn viscous_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    grads: Res<ViscousGradients>,
) {
    let gas = *gas;
    let visc = *visc;
    let mask = reg.get::<SolidMask>(); // None when no IBM is registered
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    assemble_viscous(&*mesh, &mut state, mask.as_deref(), &gas, &visc, Some(&grads));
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
/// Uses the same estimate as [`cfl_system`] — [`inviscid_lambda`] over the cell's
/// directional sizes from [`directional_cell_sizes`] — so a forest run and a
/// structured run at the same configured `cfl` take the same step on the same
/// geometry. (Inviscid only; the viscous term needs structured spacing and stays
/// on [`cfl_system`].)
///
/// Before 2026-12-05 this used `3 * (|V| + a) / volume^(1/3)`, which on a cube is
/// larger than the formula above by `3|V| - (|u|+|v|+|w|)` over the cell size and
/// so took a needlessly small step — a factor of 2.3 on a strong-shock case —
/// making every forest-vs-structured comparison in this repo a comparison at two
/// different temporal resolutions. `examples/bench_cfl_consistency` gates against
/// that returning.
pub fn cfl_generic_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    if let Some(dt) = config.fixed_dt {
        sstate.dt = dt;
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let h = directional_cell_sizes(&*mesh);
    let mut lambda_max = 0.0f64;
    for (c, hc) in h.iter().enumerate() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = &state.u[c];
        if u.rho <= 0.0 {
            continue;
        }
        lambda_max = lambda_max.max(inviscid_lambda(u.velocity(), eos.sound_speed(u), *hc));
    }
    let dt_local = if lambda_max > 0.0 { config.cfl / lambda_max } else { f64::INFINITY };
    sstate.dt = comm.all_reduce_min_f64(dt_local);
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

/// `Setup`: CFL-limited global timestep. Computed once per full step (on the
/// first substage) over owned cells, then min-reduced across ranks.
///
/// Structured-only, because it is the one path that also carries the **viscous**
/// spectral radius, which needs per-axis spacing. Its inviscid part is
/// [`inviscid_lambda`] with `h_i = spacing(i, ..)`, the same estimate
/// [`cfl_generic_system`] evaluates from face geometry — that is why a forest run
/// and a structured run now take the same step on the same geometry.
pub fn cfl_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    visc: Res<Viscosity>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return; // dt is held constant across a step's substages
    }
    if let Some(dt) = config.fixed_dt {
        sstate.dt = dt;
        return;
    }

    let state = reg.expect::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let [ni, nj, nk] = mesh.dims();
    let mut lambda_max = 0.0f64;
    for i in 0..ni {
        let dx = mesh.spacing(0, i);
        for j in 0..nj {
            let dy = mesh.spacing(1, j);
            for k in 0..nk {
                let dz = mesh.spacing(2, k);
                let u = &state.u[mesh.idx(i, j, k)];
                if u.rho <= 0.0 {
                    continue;
                }
                let vel = u.velocity();
                let a = eos.sound_speed(u);
                let mut lambda = inviscid_lambda(vel, a, [dx, dy, dz]);
                if config.viscous {
                    // Viscous spectral radius 2ν(1/dx²+1/dy²+1/dz²), ν = μ/ρ.
                    //
                    // The full Newtonian stress diffuses the *normal* velocity
                    // component at (4/3)ν, not ν, so the true limit is 4/3
                    // tighter than this estimate. Left as is deliberately: at the
                    // default CFL = 0.4 the resulting dt is 0.067 h²/ν against a
                    // limit of 0.125 h²/ν, ~1.9× of margin, and tightening the
                    // estimate would move dt — and so every committed example
                    // result — for no stability gain.
                    let nu = visc.mu(eos.cons_to_prim(u).t) / u.rho;
                    lambda += 2.0 * nu * (1.0 / (dx * dx) + 1.0 / (dy * dy) + 1.0 / (dz * dz));
                }
                lambda_max = lambda_max.max(lambda);
            }
        }
    }
    let dt_local = if lambda_max > 0.0 {
        config.cfl / lambda_max
    } else {
        f64::INFINITY
    };
    sstate.dt = comm.all_reduce_min_f64(dt_local);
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
        vec!["cfd_state"]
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
        app.add_resource(gas); // concrete, for the viscous transport coefficients
        app.add_resource(EosResource(Arc::new(gas))); // dyn, for flux / boundary
        // Default transport = air's Sutherland μ(T). A case that targets a chosen
        // Reynolds number overrides this with `Viscosity::Constant(μ)` after adding
        // the gas plugin (add_resource replaces by type).
        app.add_resource(Viscosity::default());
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
        Self { flux: Arc::new(cfd_riemann::Rusanov), _marker: PhantomData }
    }
    pub fn hllc() -> Self {
        Self { flux: Arc::new(cfd_riemann::Hllc), _marker: PhantomData }
    }
    /// AUSM+-up (Liou, *JCP* 214:137-170, 2006) with Liou's cut-off Mach number
    /// `m_co` — for an external flow, the free-stream Mach number. `m_co = 1`
    /// is the AUSM+ limit (`f_a = 1`); a smaller value turns on the low-Mach
    /// rescaling of the pressure/velocity diffusion terms.
    ///
    /// # Panics
    /// If `m_co` is outside `(0, 1]` — see [`cfd_riemann::AusmPlusUp`].
    pub fn ausm_plus_up(m_co: f64) -> Self {
        Self {
            flux: Arc::new(cfd_riemann::AusmPlusUp::with_cutoff_mach(m_co)),
            _marker: PhantomData,
        }
    }
    /// AUSM+-up with both of its options set explicitly: Liou's cut-off Mach
    /// number `m_co` and the interface speed of sound `a_1/2`
    /// (Liou 2006 Sec. 2.3, Eqs. 28-30 -- see
    /// [`cfd_riemann::InterfaceSoundSpeed`]).
    ///
    /// [`FluxPlugin::ausm_plus_up`] is this with
    /// `cfd_riemann::InterfaceSoundSpeed::ArithmeticMean`, which is the default
    /// and what every result committed before 2026-12-05 was produced with.
    ///
    /// # Panics
    /// If `m_co` is outside `(0, 1]`.
    pub fn ausm_plus_up_with(
        m_co: f64,
        sound_speed: cfd_riemann::InterfaceSoundSpeed,
    ) -> Self {
        Self {
            flux: Arc::new(
                cfd_riemann::AusmPlusUp::with_cutoff_mach(m_co).with_sound_speed(sound_speed),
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
        vec!["cfd_state", "eos", "mesh"]
    }
}

/// Alternative to [`FluxPlugin`]: 2nd-order **MUSCL** reconstruction. Registers
/// the slope buffer ([`MusclSlopes`]), the slope [`SlopeLimiter`], the limited
/// slope pass (`PreFlux`, after the boundary ghosts are filled), and the
/// reconstructing flux (`Flux`). Generic over the [`CartesianMesh`], so the same
/// plugin serves the uniform grid and the p4est forest. Use *instead of*
/// [`FluxPlugin`]. The limiter defaults to [`SlopeLimiter::Minmod`]; select
/// another with [`with_limiter`](MusclPlugin::with_limiter).
pub struct MusclPlugin<M: CartesianMesh> {
    flux: Arc<dyn RiemannFlux>,
    limiter: SlopeLimiter,
    _marker: PhantomData<fn() -> M>,
}

impl<M: CartesianMesh> MusclPlugin<M> {
    pub fn rusanov() -> Self {
        Self { flux: Arc::new(cfd_riemann::Rusanov), limiter: SlopeLimiter::default(), _marker: PhantomData }
    }
    pub fn hllc() -> Self {
        Self { flux: Arc::new(cfd_riemann::Hllc), limiter: SlopeLimiter::default(), _marker: PhantomData }
    }
    /// MUSCL reconstruction on top of AUSM+-up (Liou 2006). `m_co` is Liou's
    /// cut-off Mach number; see [`FluxPlugin::ausm_plus_up`].
    pub fn ausm_plus_up(m_co: f64) -> Self {
        Self {
            flux: Arc::new(cfd_riemann::AusmPlusUp::with_cutoff_mach(m_co)),
            limiter: SlopeLimiter::default(),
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
}

impl<M: CartesianMesh> Plugin for MusclPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(RiemannFluxResource(self.flux.clone()));
        app.add_resource(MusclSlopes::default());
        app.add_resource(self.limiter);
        app.add_update_system(compute_slopes_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(muscl_flux_system::<M>, MeshScheduleSet::Flux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["cfd_state", "eos", "mesh"]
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
        vec!["cfd_state", "eos", "structured_mesh"]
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
        app.add_update_system(cfl_system::<M>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
        app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
        // The inviscid flux system is registered by the flux plugin (`FluxPlugin`
        // or `FastFluxPlugin`); SolverPlugin only requires `riemann_flux`.
        if self.config.viscous {
            // The gradient tensor and its own targeted halo exchange, in
            // `PreFlux` — after the BC ghosts are filled, before the sweep that
            // reads them. This is what makes the viscous operator bitwise
            // rank-count invariant; see `ViscousGradients`.
            app.add_resource(ViscousGradients::default());
            app.add_update_system(viscous_gradient_system::<M>, MeshScheduleSet::PreFlux);
            app.add_update_system(viscous_system::<M>, MeshScheduleSet::Flux);
        }
        app.add_update_system(update_system, MeshScheduleSet::Update);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["solver"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["cfd_state", "eos", "riemann_flux", "time_integrator", "mesh", "boundary_conditions"]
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
/// systems. (It does **not** add the viscous terms or the structured fast path —
/// those require `StructuredMesh` and stay on [`SolverPlugin`].)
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
        app.add_update_system(cfl_generic_system::<M>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
        app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["cfd_state", "solver"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "mesh", "eos", "riemann_flux", "time_integrator", "boundary_conditions"]
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod viscous_tests;
