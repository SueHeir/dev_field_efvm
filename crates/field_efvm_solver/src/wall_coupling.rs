//! **Quasi-steady periodic wall-temperature re-solve driver** for two-way
//! flow–material thermal coupling (`T_w(s, t)` ↔ `q_w(s, t)`).
//!
//! ## Motivation
//!
//! In aerothermal flow–material coupling (e.g. a compressible boundary layer
//! heating a solid heat shield), the fluid relaxation time scale is orders of
//! magnitude shorter than the solid conduction/ablation time scale. Advancing
//! the CFD solver step-for-step with the solid over tens of seconds is
//! prohibitive; instead, the coupled loop advances on a sequence of external
//! **coupling epochs** `t_0, t_1, ..., t_N`:
//!
//! 1. The material-response solver provides the current wall temperature
//!    distribution `T_w(s, t_k)` as a [`SolidWallThermal`] (typically
//!    [`SolidWallThermal::Field`] for a spatially varying wall).
//! 2. [`QuasiSteadyWallDriver`] installs that [`SolidWallThermal`] on the
//!    warm-started CFD [`App`] and relaxes the flow until the relative L∞
//!    change in owned fluid conserved state over `check_interval` full steps
//!    drops to or below `steady_tol` (or hits `max_steps_per_resolve` /
//!    `max_secs_per_resolve`).
//! 3. The material-response solver reads the converged wall heat flux
//!    `q_w(s, t_k)` from the `App`, advances the solid over `Δt_couple`, and
//!    produces `T_w(s, t_{k+1})` for the next epoch.
//!
//! This module stays completely agnostic to the solid/material-response solver:
//! it communicates through [`SolidWallThermal`] and user-supplied closures,
//! works with any [`FvMesh`] and any registered [`crate::TimeIntegrator`], and
//! reuses its own scratch snapshot buffer so the convergence check allocates
//! nothing inside the stepping loop.

use std::time::Instant;

use field_efvm_state::{CfdState, ConsVar, SolidMask, SolidWallThermal};
use field_core::{FieldRegistry, FvMesh};
use grass_app::prelude::*;

use crate::diagnostics::owned_cells;
use crate::time_target::substeps_per_step;
use crate::SolverState;

/// Configuration for [`QuasiSteadyWallDriver`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuasiSteadyConfig {
    /// Relative L∞ fluid-state change threshold over `check_interval` full
    /// steps that declares the flow quasi-steady.
    pub steady_tol: f64,
    /// Number of full solver steps between consecutive steady-state checks.
    pub check_interval: u64,
    /// Minimum number of full solver steps executed per epoch before
    /// convergence may trigger, so an updated wall BC always propagates into
    /// the near-wall cells.
    pub min_steps_per_resolve: u64,
    /// Hard upper bound on full solver steps per epoch.
    pub max_steps_per_resolve: u64,
    /// Optional wall-clock cap (s) per epoch (`None` = no wall-clock limit).
    pub max_secs_per_resolve: Option<f64>,
    /// Denominator floor used when forming relative componentwise state changes
    /// so near-zero velocity components in quiescent gas never divide by zero.
    pub scale_floor: f64,
}

impl Default for QuasiSteadyConfig {
    fn default() -> Self {
        Self {
            steady_tol: 1e-6,
            check_interval: 10,
            min_steps_per_resolve: 10,
            max_steps_per_resolve: 5_000,
            max_secs_per_resolve: None,
            scale_floor: 1e-12,
        }
    }
}

impl QuasiSteadyConfig {
    /// Default configuration (`steady_tol = 1e-6`, `check_interval = 10`,
    /// `min_steps_per_resolve = 10`, `max_steps_per_resolve = 5000`).
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the relative L∞ steady-state convergence tolerance.
    pub fn with_steady_tol(mut self, steady_tol: f64) -> Self {
        self.steady_tol = steady_tol;
        self
    }

    /// Set how many full solver steps elapse between steady-state checks.
    pub fn with_check_interval(mut self, check_interval: u64) -> Self {
        self.check_interval = check_interval;
        self
    }

    /// Set the minimum number of full steps executed per re-solve epoch.
    pub fn with_min_steps(mut self, min_steps: u64) -> Self {
        self.min_steps_per_resolve = min_steps;
        self
    }

    /// Set the maximum number of full steps executed per re-solve epoch.
    pub fn with_max_steps(mut self, max_steps: u64) -> Self {
        self.max_steps_per_resolve = max_steps;
        self
    }

    /// Set an optional per-epoch wall-clock cap in seconds.
    pub fn with_max_secs(mut self, max_secs: f64) -> Self {
        self.max_secs_per_resolve = Some(max_secs);
        self
    }

    /// Set the denominator floor for relative state-change norms.
    pub fn with_scale_floor(mut self, scale_floor: f64) -> Self {
        self.scale_floor = scale_floor;
        self
    }

    /// Validate all configuration parameters, panicking on invalid values.
    pub fn validate(&self) {
        assert!(
            self.steady_tol > 0.0 && self.steady_tol.is_finite(),
            "QuasiSteadyConfig::steady_tol must be positive and finite, got {}",
            self.steady_tol
        );
        assert!(
            self.check_interval >= 1,
            "QuasiSteadyConfig::check_interval must be >= 1, got {}",
            self.check_interval
        );
        assert!(
            self.max_steps_per_resolve >= 1,
            "QuasiSteadyConfig::max_steps_per_resolve must be >= 1, got {}",
            self.max_steps_per_resolve
        );
        assert!(
            self.min_steps_per_resolve <= self.max_steps_per_resolve,
            "QuasiSteadyConfig::min_steps_per_resolve ({}) exceeds max_steps_per_resolve ({})",
            self.min_steps_per_resolve,
            self.max_steps_per_resolve
        );
        if let Some(s) = self.max_secs_per_resolve {
            assert!(
                s > 0.0 && s.is_finite(),
                "QuasiSteadyConfig::max_secs_per_resolve must be positive and finite, got {s}"
            );
        }
        assert!(
            self.scale_floor > 0.0 && self.scale_floor.is_finite(),
            "QuasiSteadyConfig::scale_floor must be positive and finite, got {}",
            self.scale_floor
        );
    }
}

/// Why a single quasi-steady flow re-solve epoch stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuasiSteadyStopReason {
    /// Relative fluid-state change fell at or below [`QuasiSteadyConfig::steady_tol`].
    Converged,
    /// Reached [`QuasiSteadyConfig::max_steps_per_resolve`] without converging.
    MaxSteps,
    /// Reached [`QuasiSteadyConfig::max_secs_per_resolve`] without converging.
    WallClockCap,
    /// Stopped early because the user-supplied per-check hook returned `false`.
    StoppedByHook,
}

/// Summary of one quasi-steady flow re-solve epoch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuasiSteadyEpochReport {
    /// Zero-based coupling epoch index.
    pub epoch: usize,
    /// External coupling (material) time (s) at which this epoch ran.
    pub coupling_time: f64,
    /// Number of full CFD steps taken during this re-solve.
    pub steps_taken: u64,
    /// Cumulative CFD solver step count at the end of this epoch.
    pub total_solver_steps: u64,
    /// Cumulative CFD solver time (s) at the end of this epoch.
    pub solver_time: f64,
    /// Final relative L∞ fluid-state change measured over the last check window.
    pub final_rel_change: f64,
    /// Why this epoch terminated.
    pub stop_reason: QuasiSteadyStopReason,
}

impl QuasiSteadyEpochReport {
    /// Returns `true` if the epoch terminated by meeting `steady_tol`.
    #[inline]
    pub fn converged(&self) -> bool {
        self.stop_reason == QuasiSteadyStopReason::Converged
    }
}

/// Maximum relative componentwise change between two conserved-state snapshots
/// `prev` and `curr` over all **owned, non-solid** cells of `mesh`.
///
/// Solid cells (where `mask` is `Some` and `mask.solid[c]` is `true`) are
/// excluded so ghost-cell mirroring updates do not mask or distort fluid
/// convergence. Each component is normalized by its dimensionally consistent
/// field-wide scale over owned fluid cells:
///
/// - density `ρ`: `max(|ρ|, scale_floor)`
/// - total energy `ρE`: `max(|ρE|, scale_floor)`
/// - momentum `ρu, ρv, ρw`: `max(max |ρu⃗|, sqrt(max |ρ| · max |ρE|), scale_floor)`
///
/// Using the field-wide acoustic/momentum scale prevents a near-zero velocity
/// component (e.g. transverse velocity on a symmetry plane or quiescent
/// conduction) from yielding a spurious `O(1)` relative change as it decays
/// exponentially toward zero. Returns [`f64::NAN`] if any owned fluid cell
/// contains a non-finite value.
pub fn fluid_state_rel_change<M: FvMesh>(
    mesh: &M,
    prev: &[ConsVar],
    curr: &[ConsVar],
    mask: Option<&SolidMask>,
    scale_floor: f64,
) -> f64 {
    assert_eq!(
        prev.len(),
        curr.len(),
        "fluid_state_rel_change snapshot length mismatch: {} vs {}",
        prev.len(),
        curr.len()
    );
    let mut max_rho = 0.0_f64;
    let mut max_mom = 0.0_f64;
    let mut max_e = 0.0_f64;
    for c in owned_cells(mesh) {
        if mask.is_some_and(|m| m.solid[c]) {
            continue;
        }
        for s in [prev[c], curr[c]] {
            let v = [s.rho, s.rho_u, s.rho_v, s.rho_w, s.rho_e];
            if !v.iter().all(|x| x.is_finite()) {
                return f64::NAN;
            }
            max_rho = max_rho.max(s.rho.abs());
            let mom = (s.rho_u * s.rho_u + s.rho_v * s.rho_v + s.rho_w * s.rho_w).sqrt();
            max_mom = max_mom.max(mom);
            max_e = max_e.max(s.rho_e.abs());
        }
    }
    let rho_scale = max_rho.max(scale_floor);
    let e_scale = max_e.max(scale_floor);
    let mom_scale = max_mom.max((max_rho * max_e).sqrt()).max(scale_floor);
    let scales = [rho_scale, mom_scale, mom_scale, mom_scale, e_scale];

    let mut worst = 0.0_f64;
    for c in owned_cells(mesh) {
        if mask.is_some_and(|m| m.solid[c]) {
            continue;
        }
        let a = prev[c];
        let b = curr[c];
        let diffs = [
            (b.rho - a.rho).abs(),
            (b.rho_u - a.rho_u).abs(),
            (b.rho_v - a.rho_v).abs(),
            (b.rho_w - a.rho_w).abs(),
            (b.rho_e - a.rho_e).abs(),
        ];
        for k in 0..5 {
            let rel = diffs[k] / scales[k];
            if rel > worst {
                worst = rel;
            }
        }
    }
    worst
}

/// Reusable driver that relaxes a warm-started CFD [`App`] to quasi-steady
/// state whenever an external thermal/material-response solver updates
/// [`SolidWallThermal`].
#[derive(Debug, Clone)]
pub struct QuasiSteadyWallDriver {
    config: QuasiSteadyConfig,
    prev_u: Vec<ConsVar>,
}

impl QuasiSteadyWallDriver {
    /// Create a driver with the given [`QuasiSteadyConfig`].
    ///
    /// Panics if `config` fails [`QuasiSteadyConfig::validate`].
    pub fn new(config: QuasiSteadyConfig) -> Self {
        config.validate();
        Self { config, prev_u: Vec::new() }
    }

    /// The driver's active configuration.
    #[inline]
    pub fn config(&self) -> QuasiSteadyConfig {
        self.config
    }

    /// Generate `n_epochs` uniformly spaced coupling times
    /// `[t_start, t_start + dt_couple, ..., t_start + (n_epochs - 1) * dt_couple]`.
    pub fn uniform_coupling_times(t_start: f64, dt_couple: f64, n_epochs: usize) -> Vec<f64> {
        assert!(t_start.is_finite(), "t_start must be finite, got {t_start}");
        assert!(
            dt_couple > 0.0 && dt_couple.is_finite(),
            "dt_couple must be positive and finite, got {dt_couple}"
        );
        (0..n_epochs).map(|k| t_start + (k as f64) * dt_couple).collect()
    }

    /// Install `wall_thermal` on `app` and relax the flow from its current
    /// warm-started state until quasi-steady convergence (or a step / wall-clock
    /// cap).
    pub fn resolve_epoch<M: FvMesh + Send + Sync + 'static>(
        &mut self,
        app: &mut App,
        epoch: usize,
        coupling_time: f64,
        wall_thermal: SolidWallThermal,
    ) -> QuasiSteadyEpochReport {
        self.resolve_epoch_with::<M>(app, epoch, coupling_time, wall_thermal, |_, _, _| true)
    }

    /// Like [`resolve_epoch`](Self::resolve_epoch), with a callback invoked at
    /// every steady-state check window `(steps_taken, rel_change, &App) -> bool`.
    /// Return `false` from `on_check` to terminate the epoch early with
    /// [`QuasiSteadyStopReason::StoppedByHook`].
    pub fn resolve_epoch_with<M: FvMesh + Send + Sync + 'static>(
        &mut self,
        app: &mut App,
        epoch: usize,
        coupling_time: f64,
        wall_thermal: SolidWallThermal,
        mut on_check: impl FnMut(u64, f64, &App) -> bool,
    ) -> QuasiSteadyEpochReport {
        app.add_resource(wall_thermal);
        let n_sub = substeps_per_step(app);
        assert!(n_sub >= 1, "integrator reports {n_sub} substeps per step");

        // Snapshot current conserved state into our reusable buffer.
        {
            let reg = app
                .get_resource_ref::<FieldRegistry>()
                .expect("FieldRegistry resource missing");
            let state = reg.expect::<CfdState>("CfdState not registered");
            self.prev_u.clear();
            self.prev_u.extend_from_slice(&state.u);
        }

        let t0 = Instant::now();
        let mut steps_taken = 0u64;
        let mut final_rel_change = f64::INFINITY;
        let mut stop_reason = QuasiSteadyStopReason::MaxSteps;

        while steps_taken < self.config.max_steps_per_resolve {
            for _ in 0..n_sub {
                app.run();
            }
            steps_taken += 1;

            let is_check_step = steps_taken.is_multiple_of(self.config.check_interval)
                || steps_taken == self.config.max_steps_per_resolve;
            if !is_check_step {
                continue;
            }

            let rel_change = {
                let mesh = app.get_resource_ref::<M>().expect("Mesh resource missing");
                let reg = app
                    .get_resource_ref::<FieldRegistry>()
                    .expect("FieldRegistry resource missing");
                let state = reg.expect::<CfdState>("CfdState not registered");
                let mask = reg.get::<SolidMask>();
                let rc = fluid_state_rel_change(
                    &*mesh,
                    &self.prev_u,
                    &state.u,
                    mask.as_deref(),
                    self.config.scale_floor,
                );
                self.prev_u.clear();
                self.prev_u.extend_from_slice(&state.u);
                rc
            };
            final_rel_change = rel_change;

            if !on_check(steps_taken, rel_change, app) {
                stop_reason = QuasiSteadyStopReason::StoppedByHook;
                break;
            }
            if steps_taken >= self.config.min_steps_per_resolve
                && rel_change.is_finite()
                && rel_change <= self.config.steady_tol
            {
                stop_reason = QuasiSteadyStopReason::Converged;
                break;
            }
            if let Some(max_s) = self.config.max_secs_per_resolve {
                if t0.elapsed().as_secs_f64() >= max_s {
                    stop_reason = QuasiSteadyStopReason::WallClockCap;
                    break;
                }
            }
        }

        let ss = app
            .get_resource_ref::<SolverState>()
            .expect("SolverState resource missing");
        QuasiSteadyEpochReport {
            epoch,
            coupling_time,
            steps_taken,
            total_solver_steps: ss.step,
            solver_time: ss.time,
            final_rel_change,
            stop_reason,
        }
    }

    /// Run a periodic sequence of quasi-steady wall-temperature re-solves over
    /// `coupling_times` with two-way thermal feedback.
    ///
    /// Epoch `0` runs with `initial_wall_thermal`. After each epoch `k`
    /// finishes, `on_epoch_converged(&QuasiSteadyEpochReport, &App)` is invoked
    /// so the caller (e.g. a material-response solver) can read the converged
    /// wall heat flux `q_w(s, t_k)`, advance its solid state, and return:
    ///
    /// - `Some(next_wall_thermal)` to supply the updated [`SolidWallThermal`]
    ///   for epoch `k + 1`, or
    /// - `None` to terminate the outer coupling loop early.
    ///
    /// Using a single callback avoids split mutable borrows on the caller's
    /// material-response state.
    pub fn run_periodic<M: FvMesh + Send + Sync + 'static>(
        &mut self,
        app: &mut App,
        coupling_times: &[f64],
        initial_wall_thermal: SolidWallThermal,
        mut on_epoch_converged: impl FnMut(&QuasiSteadyEpochReport, &App) -> Option<SolidWallThermal>,
    ) -> Vec<QuasiSteadyEpochReport> {
        let mut reports = Vec::with_capacity(coupling_times.len());
        let mut current_thermal = initial_wall_thermal;
        for (epoch, &coupling_time) in coupling_times.iter().enumerate() {
            let report = self.resolve_epoch::<M>(app, epoch, coupling_time, current_thermal);
            let next_thermal = on_epoch_converged(&report, app);
            reports.push(report);
            match next_thermal {
                Some(t) if epoch + 1 < coupling_times.len() => current_thermal = t,
                _ => break,
            }
        }
        reports
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_core::{StructuredMesh, UniformMesh, UniformMeshConfig};

    fn test_mesh() -> UniformMesh {
        UniformMesh::from_config(&UniformMeshConfig {
            nx: 2,
            ny: 2,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        })
    }

    #[test]
    fn fluid_state_rel_change_ignores_solid_cells_and_detects_nan() {
        let mesh = test_mesh();
        let n = mesh.n_cells_total();
        let base = ConsVar::new(1.0, 0.0, 0.0, 0.0, 2.5);
        let prev = vec![base; n];
        let mut curr = prev.clone();
        let mut solid = vec![false; n];

        let c_solid = mesh.idx(0, 0, 0);
        let c_fluid = mesh.idx(1, 0, 0);
        solid[c_solid] = true;
        // Large change in a solid cell must be ignored.
        curr[c_solid] = ConsVar::new(50.0, 0.0, 0.0, 0.0, 500.0);
        let mask = SolidMask { solid };
        let rc = fluid_state_rel_change(&mesh, &prev, &curr, Some(&mask), 1e-12);
        assert_eq!(rc, 0.0);

        // 1% change in an owned fluid cell is reported accurately.
        curr[c_fluid].rho_e = 2.525;
        let rc = fluid_state_rel_change(&mesh, &prev, &curr, Some(&mask), 1e-12);
        let expected = 0.025 / 2.525;
        assert!((rc - expected).abs() < 1e-14);

        // Tiny decaying momentum noise in a quiescent fluid must scale against
        // sqrt(rho * rho_e), not against its own ~1e-9 magnitude.
        curr[c_fluid].rho_e = 2.5;
        let mut prev_q = prev.clone();
        prev_q[c_fluid].rho_u = 1e-9;
        curr[c_fluid].rho_u = 0.5e-9;
        let rc_mom = fluid_state_rel_change(&mesh, &prev_q, &curr, Some(&mask), 1e-12);
        assert!(rc_mom < 1e-9, "quiescent momentum noise should be tiny, got {rc_mom}");

        // Non-finite owned fluid cell yields NaN.
        curr[c_fluid].rho = f64::NAN;
        let rc = fluid_state_rel_change(&mesh, &prev, &curr, Some(&mask), 1e-12);
        assert!(rc.is_nan());
    }

    #[test]
    fn uniform_coupling_times_builds_expected_schedule() {
        let times = QuasiSteadyWallDriver::uniform_coupling_times(0.0, 0.25, 4);
        assert_eq!(times, vec![0.0, 0.25, 0.5, 0.75]);
    }
}
