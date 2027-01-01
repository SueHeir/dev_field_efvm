//! `field_efvm_steady` — steady-state acceleration and convergence monitoring for the
//! explicit CFD tier.
//!
//! Three independent, opt-in GRASS plugins:
//!
//! | plugin | what it does | phase |
//! |---|---|---|
//! | [`LocalTimeSteppingPlugin`] | per-cell (local) CFL time step for steady problems | `PreUpdate` |
//! | [`ResidualMonitorPlugin`] | records the per-step residual history | `PostFlux` |
//! | [`SteadyStopPlugin`] | evaluates a steadiness stop criterion from that history | `Output` |
//!
//! # Not the same thing as `field_efvm_output`'s residual probe
//!
//! There are now two residual monitors in this workspace and they measure
//! **different quantities**. Picking the wrong one gives a number that looks
//! plausible and means something else, so:
//!
//! * [`ResidualMonitorPlugin`] here records the **right-hand side**,
//!   `‖R_m(U)‖₂` for each of the five conserved equations separately. `R(U) = 0`
//!   is the *definition* of the steady state, so this is the residual a
//!   convergence criterion should be built on — and it is what
//!   [`SteadyStopPlugin`] consumes. It is a snapshot of one state: no history is
//!   needed to evaluate it, and it does not depend on the time step.
//! * `field_efvm_output::DensityResidualMonitor` / `ResidualProbePlugin` records the
//!   **change in the solution** between two sampled states, `‖ρ(n) − ρ(n−k)‖₂`,
//!   density only. That is the quantity Kitamura & Shima's shock-robustness
//!   grading counts orders of reduction in, which is why `bench_carbuncle`
//!   reports it.
//!
//! The practical difference: a solution-change norm is proportional to `dt`, so
//! under local time stepping (where each cell has its own `dt`) it is not even
//! comparable between a global-`dt` and a local-`dt` run of the same case. The
//! RHS norm is, which is exactly why `examples/bench_local_time_stepping` can
//! gate one march against the other on it. Use `field_efvm_output`'s probe to report
//! orders of residual reduction in the Kitamura sense; use this one to decide
//! whether a steady case has converged.
//!
//! # Why local time stepping
//!
//! The steady viscous hypersonic cases (double cone, cylinder heating, Billig
//! standoff, Blasius) are dominated by *settling time*: an explicit solver with
//! one global `dt` advances **every** cell at the stability limit of the single
//! worst cell. In a hypersonic bow-shock flow that worst cell is in the hot
//! post-shock gas (large sound speed) or, on a wall-clustered mesh, in the first
//! wall-normal cell (tiny `dy`, viscous limit `2ν/dy²`). Every other cell is
//! then advanced far below its own stability limit, so information crosses the
//! domain many times more slowly than it has to.
//!
//! Because the converged steady state is defined by `R(U) = 0`, the path taken
//! to it is irrelevant: scaling each cell's update by its own stable step changes
//! the transient but not the fixed point. That is the classical local-time-stepping
//! argument (Jameson/Schmidt/Turkel 1981 and every explicit steady Euler/NS code
//! since). Druguet, Candler & Nompelis (AIAA J 43(3), 2005) and Wright, Candler
//! & Bose (AIAA J 36(9), 1998 — DPLR) both reached for *implicit* line relaxation
//! for the converged double-cone grids; local time stepping is the cheap first
//! rung of that same ladder and is a prerequisite for sensible implicit work (the
//! residual monitor and stop criterion here are what an implicit driver would
//! need too).
//!
//! # How it is implemented — RHS scaling, not a second integrator
//!
//! [`field_efvm_solver::TimeIntegrator`] takes a **scalar** `dt`. Rather than fork the
//! integrator (and have two copies of SSP-RK3 to keep in step), this crate uses
//! the algebraic identity
//!
//! ```text
//!   U_c + dt_c · R_c  ==  U_c + dt_ref · (r_c · R_c),      r_c = dt_c / dt_ref
//! ```
//!
//! and scales the **RHS accumulator** per cell in `PreUpdate`, leaving `dt_ref`
//! (the ordinary global CFL step, `min_c dt_c`) as the integrator's scalar. Every
//! stage of SSP-RK3 then sees the same `r_c`, so the multi-stage scheme becomes a
//! per-cell SSP-RK3 with step `dt_c` — exactly what an LTS steady solver wants,
//! and the existing integrator, flux, MUSCL, boundary and IBM code is untouched.
//!
//! Consequences, stated plainly:
//!
//! * `SolverState::time` is **meaningless** once LTS is active: the cells are no
//!   longer on a common clock. [`LocalTimeStep::active`] is the flag to report
//!   that with. Use step count, not time, as the x-axis.
//! * The scheme is **not time-accurate** under LTS. That is the point, and it is
//!   why the plugin is inert unless you both add it *and* set
//!   [`LocalTimeStepConfig::enabled`]`= true` — see [`LocalTimeSteppingPlugin`].
//!
//! # Off by default
//!
//! Nothing in `field_efvm_solver`'s plugin bundles references this crate, so a case that
//! does not `add_plugins(LocalTimeSteppingPlugin)` is bit-for-bit unaffected.
//! Additionally [`LocalTimeStepConfig::default()`] has `enabled: false`, so even
//! an added plugin is a no-op until switched on: `local_time_step_system` returns
//! before touching `CfdState`. `examples/bench_local_time_stepping` gates both
//! halves of that claim bitwise.

mod settled;
pub use settled::{largest, Settled, SettledRule, SettledTest};

use std::marker::PhantomData;

use field_efvm_eos::{Eos, EosResource, Prandtl, TransportModel, Viscosity};
use field_efvm_solver::{
    cell_diffusive_lambda, inviscid_lambda, LocalTimeStepActive, RkStage, SolverConfig, SolverState,
};
use field_efvm_state::{CfdState, EddyViscosity, SolidMask, TurbulentPrandtl};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

// ─── Local time stepping ─────────────────────────────────────────────────────

/// Knobs for [`LocalTimeSteppingPlugin`]. Deserializable from a
/// `[local_time_stepping]` config section.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct LocalTimeStepConfig {
    /// Master switch. **`false` by default** — the plugin may be present in the
    /// app and still change nothing, which is what makes it safe to compose into
    /// a shared setup function used by time-accurate cases.
    pub enabled: bool,
    /// CFL number for the *per-cell* step. `None` inherits
    /// [`SolverConfig::cfl`], which is the right default: the per-cell step is
    /// then the same stability formula as the global step, just not minimised
    /// over cells, so `r_c >= 1` identically and `r_c == 1` in the worst cell.
    pub cfl: Option<f64>,
    /// Upper bound on `r_c = dt_c / dt_ref`.
    ///
    /// Unbounded LTS is what the classical references do, but on a
    /// wall-clustered or IBM mesh the spread can reach 10⁴–10⁶, and the cells
    /// taking the largest steps then run with essentially no coupling to the
    /// rest of the mesh for many global steps — in practice that shows up as a
    /// slow, grid-scale wobble that delays rather than hastens convergence. A
    /// finite cap is the standard remedy. The count of cells hitting the cap is
    /// reported in [`LocalTimeStep::n_clamped_high`], so the cap is never silent.
    pub max_ratio: f64,
    /// Ramp the ratio in linearly over this many steps:
    /// `r_eff = 1 + (r_c - 1)·min(1, step/ramp_steps)`. `0` disables the ramp.
    /// Hypersonic starts are violent; easing in means the first few hundred
    /// steps are plain global stepping while the bow shock forms.
    pub ramp_steps: u64,
}

impl Default for LocalTimeStepConfig {
    fn default() -> Self {
        Self { enabled: false, cfl: None, max_ratio: 50.0, ramp_steps: 0 }
    }
}

/// Per-cell time-step ratios and their diagnostics, recomputed once per step.
#[derive(Default)]
pub struct LocalTimeStep {
    /// `r_c = dt_c / dt_ref` per cell (length `mesh.n_cells_total()`), already
    /// clamped and ramped. `1.0` for non-local, solid and non-physical cells.
    pub ratio: Vec<f64>,
    /// Smallest per-cell stable step found this step (`== dt_ref` modulo the
    /// MPI reduction, when `cfl` is inherited).
    pub dt_min: f64,
    /// Largest per-cell stable step found this step, before clamping.
    pub dt_max: f64,
    /// Largest applied ratio.
    pub ratio_max: f64,
    /// Mean applied ratio over owned fluid cells — the honest first-order
    /// estimate of the speedup in steps-to-steadiness.
    pub ratio_mean: f64,
    /// Cells whose ratio was capped by [`LocalTimeStepConfig::max_ratio`].
    pub n_clamped_high: usize,
    /// Cells whose raw ratio came out below 1, i.e. cells for which `dt_ref` is
    /// *already* past their stability limit. With a CFL-derived `dt_ref` this is
    /// always 0; a non-zero count means `SolverConfig::fixed_dt` (or a different
    /// LTS `cfl`) is being used and the global step is itself unstable somewhere.
    pub n_clamped_low: usize,
    /// True on steps where the scaling was actually applied. When this has ever
    /// been true, `SolverState::time` is no longer a physical time.
    pub active: bool,
}

impl LocalTimeStep {
    /// Cells counted in `ratio_mean` (owned fluid cells).
    pub fn describe(&self) -> String {
        format!(
            "LTS active={} dt in [{:.3e}, {:.3e}] r_max={:.2} r_mean={:.2} capped={} subunit={}",
            self.active,
            self.dt_min,
            self.dt_max,
            self.ratio_max,
            self.ratio_mean,
            self.n_clamped_high,
            self.n_clamped_low,
        )
    }
}

/// Per-cell inviscid+viscous spectral radius, the same formula
/// [`field_efvm_solver::cfl_system`] minimises over. Returns `None` for a
/// non-physical cell.
///
/// The inviscid part is [`field_efvm_solver::inviscid_lambda`] itself, not a copy of
/// it: that function is the single signal-speed estimate both of the solver's
/// CFL paths use, so a per-cell `dt = cfl / lambda` here is by construction the
/// step the global path would have taken had this cell been the limiting one.
/// Calling it rather than re-typing the three terms is what keeps
/// `dt_global == min_cells dt_c` exact, which the `ratio >= 1` clamp in
/// [`local_time_step_system`] relies on. The viscous/conduction term is
/// [`field_efvm_solver::cell_diffusive_lambda`] itself, for the same reason: it is the single
/// diffusive rate that every CFL system adds, so this helper
/// cannot drift from them.
// Eight arguments, deliberately. The doc above is explicit that this helper
// exists to re-use `cfl_system`'s exact term list so `dt_global ==
// min_cells dt_c` stays bit-exact; bundling them into a struct would hide
// the very correspondence that makes the identity checkable.
#[allow(clippy::too_many_arguments)]
fn lambda_cell<M: StructuredMesh>(
    mesh: &M,
    u: &field_efvm_state::ConsVar,
    eos: &dyn Eos,
    transport: Option<&TransportModel>,
    eddy: Option<(f64, TurbulentPrandtl)>,
    i: usize,
    j: usize,
    k: usize,
) -> Option<f64> {
    // `!(x > 0.0)`, not `x <= 0.0`: the negated form is false for NaN, so a NaN
    // density is rejected here. `x <= 0.0` is *true*-less for NaN and would let
    // it through to become a NaN `lambda`, a NaN `dt_c` and a silently poisoned
    // ratio. clippy's `neg_cmp_op_on_partial_ord` suggests rewriting this; do
    // not take the suggestion. Same idiom, same reason, for `dt_ref` below and
    // throughout `field_efvm_solver`.
    if !(u.rho > 0.0) || !u.rho.is_finite() || !u.rho_e.is_finite() {
        return None;
    }
    let dx = mesh.spacing(0, i);
    let dy = mesh.spacing(1, j);
    let dz = mesh.spacing(2, k);
    let vel = u.velocity();
    let a = eos.sound_speed(u);
    if !a.is_finite() {
        return None;
    }
    let mut lambda = inviscid_lambda(vel, a, [dx, dy, dz]);
    if let Some(model) = transport {
        lambda += cell_diffusive_lambda(u, eos, model, eddy, [dx, dy, dz]);
    }
    if lambda > 0.0 && lambda.is_finite() {
        Some(lambda)
    } else {
        None
    }
}

/// Transport of the local steps, `None` in an inviscid run or with local steps switched off.
/// [`local_step_transport_system`] sets it.
#[derive(Clone, Copy, Debug, Default)]
pub struct LocalStepTransport(Option<(TransportModel, TurbulentPrandtl)>);

/// `PreUpdate`, before [`local_time_step_system`]: choose the transport as
/// [`field_efvm_solver::cfl_system`] does, `Res<TransportModel>` if registered and otherwise
/// [`Viscosity`] with [`Prandtl`] (air's 0.72 when absent).
///
/// A system of its own because a system has at most ten parameters.
///
/// # Panics
/// In a viscous run without [`TransportModel`] and [`Viscosity`].
pub fn local_step_transport_system(
    solver: Res<SolverConfig>,
    cfg: Res<LocalTimeStepConfig>,
    visc: Option<Res<Viscosity>>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    pr_t: Option<Res<TurbulentPrandtl>>,
    mut chosen: ResMut<LocalStepTransport>,
) {
    chosen.0 = (cfg.enabled && solver.viscous).then(|| {
        let model = transport.as_deref().copied().unwrap_or_else(|| {
            let visc = visc.as_deref().expect(
                "local time steps of a viscous run need Res<Viscosity> or Res<TransportModel>",
            );
            let prandtl = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
            TransportModel::from_resources(*visc, prandtl)
        });
        (model, pr_t.as_deref().copied().unwrap_or(TurbulentPrandtl::AIR))
    });
}

/// `PreUpdate`: compute the per-cell ratios (once per step, on the first RK
/// stage) and scale the RHS accumulator by them (every stage).
///
/// Runs **after** [`residual_system`] (`PostFlux`) by construction, so the
/// recorded residual history is the physical `R(U)`, directly comparable between
/// a global-`dt` and a local-`dt` run of the same case.
// None of the arguments can be grouped: every one is a resource the
// GRASS scheduler injects *by type*, so a struct wrapper would simply not be
// injectable. Same situation as `field_efvm_ibm`'s `fsi_step_system`.
#[allow(clippy::too_many_arguments)]
pub fn local_time_step_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    transport: Res<LocalStepTransport>,
    solver: Res<SolverConfig>,
    cfg: Res<LocalTimeStepConfig>,
    sstate: Res<SolverState>,
    mut lts: ResMut<LocalTimeStep>,
    mut active: ResMut<LocalTimeStepActive>,
) {
    active.0 = false;
    if !cfg.enabled {
        // Inert: no borrow of CfdState, no write, nothing to undo.
        lts.active = false;
        return;
    }
    let dt_ref = sstate.dt;
    if !(dt_ref > 0.0) || !dt_ref.is_finite() {
        lts.active = false;
        return;
    }
    let n_total = mesh.n_cells_total();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let solid = reg.get::<SolidMask>();
    let eddy = reg.get::<EddyViscosity>();

    if sstate.rk_stage == RkStage::First {
        let eos: &dyn Eos = &*eos.0;
        let cfl = cfg.cfl.unwrap_or(solver.cfl);
        if lts.ratio.len() != n_total {
            lts.ratio = vec![1.0; n_total];
        }
        let ramp = if cfg.ramp_steps == 0 {
            1.0
        } else {
            (sstate.step as f64 / cfg.ramp_steps as f64).min(1.0)
        };
        let mut dt_min = f64::INFINITY;
        let mut dt_max = 0.0f64;
        let mut ratio_max = 1.0f64;
        let mut ratio_sum = 0.0f64;
        let mut n_fluid = 0usize;
        let mut n_hi = 0usize;
        let mut n_lo = 0usize;

        let [ni, nj, nk] = mesh.dims();
        for r in lts.ratio.iter_mut() {
            *r = 1.0;
        }
        for i in 0..ni {
            for j in 0..nj {
                for k in 0..nk {
                    let c = mesh.idx(i, j, k);
                    if !mesh.is_local_cell(c) {
                        continue;
                    }
                    if solid.as_ref().is_some_and(|m| m.solid[c]) {
                        // A solid cell's state is overwritten by the IBM ghost
                        // mirror every substep, so its λ is meaningless and its
                        // RHS must not be rescaled.
                        continue;
                    }
                    let model = transport.0.as_ref().map(|(model, _)| model);
                    let eddy = eddy.as_deref().zip(transport.0).map(|(ev, (_, prt))| (ev.mu_t[c], prt));
                    let Some(lambda) =
                        lambda_cell(&*mesh, &state.u[c], eos, model, eddy, i, j, k)
                    else {
                        continue;
                    };
                    let dt_c = cfl / lambda;
                    dt_min = dt_min.min(dt_c);
                    dt_max = dt_max.max(dt_c);
                    let mut r = dt_c / dt_ref;
                    if r < 1.0 {
                        r = 1.0;
                        n_lo += 1;
                    }
                    if r > cfg.max_ratio {
                        r = cfg.max_ratio;
                        n_hi += 1;
                    }
                    let r_eff = 1.0 + (r - 1.0) * ramp;
                    lts.ratio[c] = r_eff;
                    ratio_max = ratio_max.max(r_eff);
                    ratio_sum += r_eff;
                    n_fluid += 1;
                }
            }
        }
        lts.dt_min = if dt_min.is_finite() { dt_min } else { 0.0 };
        lts.dt_max = dt_max;
        lts.ratio_max = ratio_max;
        lts.ratio_mean = if n_fluid > 0 { ratio_sum / n_fluid as f64 } else { 1.0 };
        lts.n_clamped_high = n_hi;
        lts.n_clamped_low = n_lo;
    }

    if lts.ratio.len() != n_total {
        // No ratios yet (first call was not a first stage) — stay inert rather
        // than guess.
        lts.active = false;
        return;
    }
    for c in 0..n_total {
        let r = lts.ratio[c];
        if r != 1.0 {
            state.rhs[c] = state.rhs[c] * r;
        }
    }
    lts.active = true;
    active.0 = true;
}

/// Per-cell (local) CFL time stepping for steady problems.
///
/// **Opt-in twice.** Adding this plugin is not enough: the shipped
/// [`LocalTimeStepConfig`] has `enabled: false`. Switch it on explicitly:
///
/// ```ignore
/// app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(
///     LocalTimeStepConfig { enabled: true, ..Default::default() },
/// ));
/// ```
///
/// That two-step design is deliberate. A shared `build_case()` helper can add
/// the plugin unconditionally and let one TOML flag decide, without any risk of
/// a time-accurate case silently losing time accuracy.
///
/// The gas, the transport and the turbulent Prandtl number are those of the run, as in
/// [`field_efvm_solver::cfl_system`], so the smallest local step is the global step. That holds
/// for the Cartesian solver only: the rate comes from the mesh spacings and from
/// [`SolverConfig::viscous`], which the axisymmetric solver does not use, so do not add this
/// plugin to an axisymmetric run.
///
/// Requires the solver (for `SolverConfig`/`SolverState`), `field_efvm_state` and
/// `eos`; provides the capability `local_time_stepping`.
pub struct LocalTimeSteppingPlugin<M: StructuredMesh> {
    config: LocalTimeStepConfig,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> LocalTimeSteppingPlugin<M> {
    pub fn new(config: LocalTimeStepConfig) -> Self {
        Self { config, _marker: PhantomData }
    }
    /// The plugin in its default, inert state.
    pub fn disabled() -> Self {
        Self::new(LocalTimeStepConfig::default())
    }
    /// Enabled with default `max_ratio`/`ramp_steps` and the solver's CFL.
    pub fn enabled() -> Self {
        Self::new(LocalTimeStepConfig { enabled: true, ..Default::default() })
    }
}

impl<M: StructuredMesh> Plugin for LocalTimeSteppingPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(LocalTimeStep::default());
        app.add_resource(LocalTimeStepActive::default());
        app.add_resource(LocalStepTransport::default());
        // Systems of one set run in the order they were added.
        app.add_update_system(local_step_transport_system, MeshScheduleSet::PreUpdate);
        app.add_update_system(local_time_step_system::<M>, MeshScheduleSet::PreUpdate);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["local_time_stepping"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "solver"]
    }
}

// ─── Residual history ────────────────────────────────────────────────────────

/// Knobs for [`ResidualMonitorPlugin`].
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct ResidualMonitorConfig {
    /// Record every `n`-th completed step (plus step 0). `1` = every step.
    pub every: u64,
    /// Which record normalises the relative history. `0` = the first record.
    /// Hypersonic starts spike well above their initial residual, so
    /// normalising on the *peak* instead is often clearer; see
    /// [`ResidualHistory::rel_to_peak`].
    pub reference_record: usize,
}

impl Default for ResidualMonitorConfig {
    fn default() -> Self {
        Self { every: 1, reference_record: 0 }
    }
}

/// One recorded residual: step, clock, and the L2 norm of each conserved
/// equation's RHS over owned fluid cells.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ResidualRecord {
    pub step: u64,
    pub time: f64,
    /// RMS of `dU_m/dt` per equation `m` in `[rho, rho_u, rho_v, rho_w, rho_e]`.
    pub l2: [f64; 5],
    /// Mean `|d rho/dt|` over owned fluid cells.
    pub l1_mass: f64,
    /// `max |d rho/dt|` over owned fluid cells.
    pub linf_mass: f64,
    /// Owned fluid cells the norms were taken over (globally summed).
    pub n_cells: u64,
    /// `max_m L2_m / L2_m^ref` over the participating equations — the drop
    /// relative to the reference record.
    pub rel_ref: f64,
    /// `max_m L2_m / peak_m` with `peak` the running maximum **up to and
    /// including this record**. This is the measure the stop criterion uses by
    /// default; see [`SteadyCriterion::normalise_on_peak`].
    pub rel_peak: f64,
}

/// Combine per-equation norms into one scale-free number: the worst ratio over
/// the equations that carry any residual at all.
///
/// The floor is the whole point. Normalising each equation on its own reference
/// breaks when an equation starts at (or near) zero — a 1-D uniform initial
/// condition has an identically zero transverse-momentum residual, so the first
/// non-zero value divided by that reference is ~1e15 and every criterion built
/// on it is nonsense. Equations whose denominator is more than twelve orders
/// below the largest are therefore excluded: they never carried a residual, so
/// they have nothing to say about convergence.
///
/// NaN if any norm in `num` is non-finite: `f64::max` would drop it.
fn worst_ratio(num: &[f64; 5], den: &[f64; 5]) -> f64 {
    if num.iter().any(|n| !n.is_finite()) {
        return f64::NAN;
    }
    let den_max = den.iter().cloned().fold(0.0f64, f64::max);
    if !(den_max > 0.0) {
        return f64::NAN;
    }
    let floor = 1e-12 * den_max;
    let mut worst = 0.0f64;
    for m in 0..5 {
        if den[m] > floor {
            worst = worst.max(num[m] / den[m]);
        }
    }
    worst
}

/// The recorded residual history.
///
/// # What is monitored, and what that does *not* prove
///
/// The norms are taken on the **unscaled** RHS (`PostFlux`, before any local
/// time-step scaling), so they are the physical `R(U)` and a global-`dt` run and
/// a local-`dt` run of the same case are directly comparable. Per-equation L2
/// norms are carried separately and the scalar convergence measure is
/// `max_m L2_m / L2_m^ref` — a max over equations, not a sum, so a converged
/// continuity equation cannot mask a still-drifting energy equation. The norms
/// are *dimensional* per equation, which is exactly why the ratio form is the
/// one used for any decision.
///
/// Honest weakness: a small residual is a necessary, not sufficient, condition
/// for a converged steady state. It cannot detect a genuinely unsteady flow that
/// has settled into a limit cycle of small amplitude, and on a case with
/// vortex shedding (or a Type V double-cone interaction, which really is
/// unsteady — Wright et al. 2000) it will stall at a residual floor instead of
/// converging. The history is kept in full so a stall is visible rather than
/// inferred.
#[derive(Default)]
pub struct ResidualHistory {
    pub records: Vec<ResidualRecord>,
    /// Reference norms the relative measure divides by.
    pub reference: Option<[f64; 5]>,
    /// Running per-equation maximum over every record so far.
    pub peak: [f64; 5],
}

impl ResidualHistory {
    /// Push one record, filling in its two relative measures from the reference
    /// and the running peak. The only way records are added, so the stored
    /// measures cannot drift from the norms they came from.
    pub fn push(&mut self, mut rec: ResidualRecord, reference_record: usize) {
        for m in (0..5).filter(|&m| rec.l2[m].is_finite()) {
            self.peak[m] = self.peak[m].max(rec.l2[m]);
        }
        if self.records.len() == reference_record {
            self.reference = Some(rec.l2);
        }
        rec.rel_ref = match self.reference {
            Some(r) => worst_ratio(&rec.l2, &r),
            None => f64::NAN,
        };
        rec.rel_peak = worst_ratio(&rec.l2, &self.peak);
        self.records.push(rec);
    }

    /// `max_m L2_m / L2_m^ref` for the record at `idx`, or `f64::NAN` when there
    /// is no such record.
    pub fn rel_at(&self, idx: usize) -> f64 {
        self.records.get(idx).map(|r| r.rel_ref).unwrap_or(f64::NAN)
    }

    /// `rel_at` of the latest record.
    pub fn rel_latest(&self) -> f64 {
        if self.records.is_empty() {
            f64::NAN
        } else {
            self.rel_at(self.records.len() - 1)
        }
    }

    /// The same measure, normalised on the running *peak* of each equation
    /// instead of on the reference record. Two reasons this is the default for
    /// the stop criterion:
    ///
    /// * a hypersonic start spikes one to two orders above its initial residual
    ///   before decaying, so the reference-normalised curve understates the
    ///   drop; and
    /// * an initial condition that is already a near-solution away from the
    ///   boundaries (a uniform freestream on a wedge, say) has a *tiny* initial
    ///   residual, and normalising on it makes any sane tolerance unreachable.
    ///   Measured: the wedge case ran 30 617 steps and reported `rel_ref`
    ///   6.7e-3 while being visibly converged.
    pub fn rel_to_peak(&self, idx: usize) -> f64 {
        self.records.get(idx).map(|r| r.rel_peak).unwrap_or(f64::NAN)
    }

    /// `step,time,l2_rho,l2_rhou,l2_rhov,l2_rhow,l2_rhoe,l1_mass,linf_mass,rel,rel_peak`
    pub fn to_csv(&self) -> String {
        let mut s = String::from(
            "step,time,l2_rho,l2_rhou,l2_rhov,l2_rhow,l2_rhoe,l1_mass,linf_mass,rel,rel_peak\n",
        );
        for r in self.records.iter() {
            s.push_str(&format!(
                "{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
                r.step,
                r.time,
                r.l2[0],
                r.l2[1],
                r.l2[2],
                r.l2[3],
                r.l2[4],
                r.l1_mass,
                r.linf_mass,
                r.rel_ref,
                r.rel_peak,
            ));
        }
        s
    }
}

/// `PostFlux`: record the residual norms of the assembled, **unscaled** RHS.
///
/// Mesh-generic (only needs `FvMesh`), and only fires on the first RK stage so
/// the recorded `R(U)` is the residual of the step's starting state.
pub fn residual_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    cfg: Res<ResidualMonitorConfig>,
    sstate: Res<SolverState>,
    mut hist: ResMut<ResidualHistory>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    let every = cfg.every.max(1);
    if !sstate.step.is_multiple_of(every) {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let solid = reg.get::<SolidMask>();

    let mut sq = [0.0f64; 5];
    let mut l1 = 0.0f64;
    let mut linf = 0.0f64;
    let mut n = 0u64;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        if solid.as_ref().is_some_and(|m| m.solid[c]) {
            continue;
        }
        let r = &state.rhs[c];
        let v = [r.rho, r.rho_u, r.rho_v, r.rho_w, r.rho_e];
        for m in 0..5 {
            sq[m] += v[m] * v[m];
        }
        l1 += r.rho.abs();
        linf = linf.max(r.rho.abs());
        n += 1;
    }
    // Reduce: sums over ranks, and a max via min of the negation (the comm
    // backend exposes sum and min only).
    for s in sq.iter_mut() {
        *s = comm.all_reduce_sum_f64(*s);
    }
    l1 = comm.all_reduce_sum_f64(l1);
    let n_global = comm.all_reduce_sum_f64(n as f64);
    let linf_global =
        if l1.is_finite() { -comm.all_reduce_min_f64(-linf) } else { f64::NAN };

    let inv_n = if n_global > 0.0 { 1.0 / n_global } else { 0.0 };
    let mut l2 = [0.0f64; 5];
    for m in 0..5 {
        l2[m] = (sq[m] * inv_n).sqrt();
    }
    let rec = ResidualRecord {
        step: sstate.step,
        time: sstate.time,
        l2,
        l1_mass: l1 * inv_n,
        linf_mass: linf_global,
        n_cells: n_global as u64,
        rel_ref: f64::NAN,
        rel_peak: f64::NAN,
    };
    let reference_record = cfg.reference_record;
    hist.push(rec, reference_record);
}

/// Records the residual history into [`ResidualHistory`]. Read-only with
/// respect to the solution, so it is safe on any case, steady or not — a
/// time-accurate run gains a convergence plot and loses nothing.
pub struct ResidualMonitorPlugin<M: FvMesh> {
    config: ResidualMonitorConfig,
    _marker: PhantomData<fn() -> M>,
}

impl<M: FvMesh> ResidualMonitorPlugin<M> {
    pub fn new(config: ResidualMonitorConfig) -> Self {
        Self { config, _marker: PhantomData }
    }
    /// Record every step.
    pub fn every_step() -> Self {
        Self::new(ResidualMonitorConfig::default())
    }
}

impl<M: FvMesh> Plugin for ResidualMonitorPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(ResidualHistory::default());
        app.add_update_system(residual_system::<M>, MeshScheduleSet::PostFlux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["residual_monitor"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "solver"]
    }
}

// ─── Steadiness stop criterion ───────────────────────────────────────────────

/// The steadiness test applied to [`ResidualHistory`].
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct SteadyCriterion {
    /// Converged when `max_m L2_m / L2_m^ref <= rel_tol`.
    pub rel_tol: f64,
    /// Additional absolute floor on the mass-residual RMS; `0` disables it.
    /// Useful when the reference record is itself tiny (a case started from an
    /// almost-converged state), which makes the relative test unreachable.
    pub abs_tol_mass: f64,
    /// Consecutive records that must satisfy the test. `> 1` guards against a
    /// transient dip through the threshold.
    pub patience: usize,
    /// Never declare steadiness before this step.
    pub min_steps: u64,
    /// Flag divergence when the relative measure exceeds this. `0` disables.
    pub divergence_factor: f64,
    /// Normalise on the running peak of each equation's residual rather than on
    /// the reference record. **Default `true`**, and it matters: see
    /// [`ResidualHistory::rel_to_peak`] for the two ways reference
    /// normalisation misleads.
    pub normalise_on_peak: bool,
}

impl Default for SteadyCriterion {
    fn default() -> Self {
        Self {
            rel_tol: 1e-6,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 0,
            divergence_factor: 1e4,
            normalise_on_peak: true,
        }
    }
}

/// Verdict of the steadiness test, updated every recorded step.
#[derive(Clone, Copy, Debug, Default)]
pub struct SteadyState {
    /// The criterion has been met. Sticky, but cleared by `non_finite` or `unusable`.
    pub reached: bool,
    /// Step at which it was first met.
    pub at_step: Option<u64>,
    /// Latest relative residual measure.
    pub rel: f64,
    /// Consecutive satisfying records so far.
    pub consecutive: usize,
    /// The residual grew past `divergence_factor`, or `non_finite` or `unusable` (sticky).
    pub diverged: bool,
    /// A residual was NaN or infinite (sticky). Such a run never becomes steady.
    pub non_finite: bool,
    /// The solver recorded an unusable fluid state (sticky). Such a run never becomes
    /// steady, even if the cell recovers.
    pub unusable: bool,
    /// Records consumed so far — lets the system be idempotent within a step.
    pub seen: usize,
}

impl SteadyState {
    fn fail(&mut self) {
        self.diverged = true;
        self.reached = false;
        self.at_step = None;
        self.consecutive = 0;
    }
}

/// `Output`: evaluate [`SteadyCriterion`] against the newest residual records.
pub fn steady_stop_system(
    crit: Res<SteadyCriterion>,
    hist: Res<ResidualHistory>,
    solver: Res<SolverState>,
    mut steady: ResMut<SteadyState>,
) {
    steady.unusable |= solver.unusable().is_some();
    evaluate_steady(&crit, &hist, &mut steady);
}

/// The steadiness test itself, as a pure function of the history and the verdict
/// so far. Consumes every record not yet `seen`, so it is idempotent within a
/// step and unit-testable without a scheduler.
pub fn evaluate_steady(
    crit: &SteadyCriterion,
    hist: &ResidualHistory,
    steady: &mut SteadyState,
) {
    if steady.unusable {
        steady.fail();
    }
    while steady.seen < hist.records.len() {
        let idx = steady.seen;
        steady.seen += 1;
        let rec = hist.records[idx];
        let rel = if crit.normalise_on_peak { rec.rel_peak } else { rec.rel_ref };
        steady.rel = rel;
        steady.non_finite |= rec.l2.iter().any(|r| !r.is_finite());
        if steady.non_finite || steady.unusable {
            steady.fail();
            continue;
        }
        if crit.divergence_factor > 0.0 && rel.is_finite() && rel > crit.divergence_factor {
            steady.diverged = true;
        }
        if !rel.is_finite() {
            steady.consecutive = 0;
            continue;
        }
        let rel_ok = rel <= crit.rel_tol;
        let abs_ok = crit.abs_tol_mass > 0.0 && rec.l2[0] <= crit.abs_tol_mass;
        if (rel_ok || abs_ok) && rec.step >= crit.min_steps {
            steady.consecutive += 1;
            if steady.consecutive >= crit.patience.max(1) && !steady.reached {
                steady.reached = true;
                steady.at_step = Some(rec.step);
            }
        } else {
            steady.consecutive = 0;
        }
    }
}

/// Evaluates a steadiness stop criterion from the residual history and publishes
/// the verdict in [`SteadyState`]. Requires [`ResidualMonitorPlugin`].
///
/// The plugin does not itself halt the loop — a GRASS App's outer loop belongs to
/// its driver — it publishes the verdict. Drivers call [`steady_reached`]:
///
/// ```ignore
/// while !steady_reached(&app) && !steady_diverged(&app) && step < max_steps {
///     app.run();
/// }
/// ```
pub struct SteadyStopPlugin {
    criterion: SteadyCriterion,
}

impl SteadyStopPlugin {
    pub fn new(criterion: SteadyCriterion) -> Self {
        Self { criterion }
    }
}

impl Plugin for SteadyStopPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.criterion);
        app.add_resource(SteadyState::default());
        app.add_update_system(steady_stop_system, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["steady_stop"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["residual_monitor"]
    }
}

/// Has the steadiness criterion been met? `false` when [`SteadyStopPlugin`] is
/// not installed, so a driver written against this helper also runs on a case
/// without the plugin (it just never stops early).
pub fn steady_reached(app: &App) -> bool {
    app.get_resource_ref::<SteadyState>().map(|s| s.reached).unwrap_or(false)
}

/// Has the run diverged, by residual growth, a non-finite residual or an unusable
/// fluid state? `false`
/// when [`SteadyStopPlugin`] is not installed.
pub fn steady_diverged(app: &App) -> bool {
    app.get_resource_ref::<SteadyState>().map(|s| s.diverged).unwrap_or(false)
}

/// The latest relative residual measure, or `NaN` when unavailable.
pub fn steady_rel(app: &App) -> f64 {
    app.get_resource_ref::<SteadyState>().map(|s| s.rel).unwrap_or(f64::NAN)
}

#[cfg(test)]
mod tests;
