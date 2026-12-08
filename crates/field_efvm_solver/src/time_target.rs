//! **Exact-time landing.** The [`TimeTarget`] resource and the plugin that clamps
//! the step so a run ends on its requested final time instead of overshooting it
//! by one resolution-dependent `dt`.
//!
//! ## Why this is a correctness fix, not a convenience
//!
//! The pattern this replaces is
//!
//! ```text
//! loop {
//!     if app.get_resource_ref::<SolverState>().unwrap().time >= t_final { break; }
//!     for _ in 0..n_sub { app.run(); }
//! }
//! ```
//!
//! which tests the clock *before* a step and then takes a whole step, so the run
//! stops at the first `t >= t_final` — somewhere in `[t_final, t_final + dt)`.
//! Because the CFL `dt` shrinks with the mesh, the overshoot shrinks with the
//! mesh too, and a convergence study built on that loop compares solutions at a
//! *different physical time on every grid*. That is a silent systematic error in
//! the measured order, not merely a sloppy stopping rule. With a `TimeTarget`
//! every grid lands on the same `t_end` to round-off, by construction.
//!
//! ## How it works
//!
//! [`TimeTargetPlugin`] registers one system in [`MeshScheduleSet::PreUpdate`] —
//! i.e. *after* whichever CFL system set `SolverState::dt` in `Setup` (or after
//! [`SolverConfig::fixed_dt`] was applied) and *before* the state update. It
//! truncates `dt` to the next target time, which is either the next requested
//! snapshot time or `t_end`:
//!
//! ```text
//! dt <- min(dt, next_target - t)
//! ```
//!
//! Nothing else about the timestep is touched: the CFL number, the viscous
//! limiter, the MPI min-reduce and a `fixed_dt` override all keep their meaning,
//! and every step but the ones that land on a target is bit-for-bit what it was.
//! Clamping is applied only on the first RK substage, so `dt` is still constant
//! across a step's substages (TVD-RK3 requires that).
//!
//! The driver side is [`advance_to_time_target`] (and
//! [`advance_to_time_target_with`] when the caller needs a per-step hook, e.g. a
//! positivity tripwire or a wall-clock cap).

use field_core::MeshScheduleSet;
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::{RkStage, SolverState, TimeIntegratorResource};

/// The time a run is trying to land on, plus any intermediate times it must also
/// land on exactly (snapshot/output times).
///
/// Register it as a resource and add [`TimeTargetPlugin`]; the plugin's system
/// does the clamping. The `times` list is sorted and filtered on construction,
/// so a caller may pass it unsorted and may include `t_end` itself or values
/// outside `(0, t_end]` — those are dropped.
pub struct TimeTarget {
    /// Final time. The run is complete once `t >= t_end - tol`.
    pub t_end: f64,
    /// Intermediate times the step must also land on exactly, ascending and
    /// strictly inside `(0, t_end)`.
    times: Vec<f64>,
    /// Landing tolerance. `None` = the default, [`TimeTarget::default_tol`].
    tol: Option<f64>,
}

impl TimeTarget {
    /// A run that lands on `t_end` and nowhere else.
    pub fn new(t_end: f64) -> Self {
        assert!(t_end.is_finite(), "TimeTarget::t_end must be finite, got {t_end}");
        Self { t_end, times: Vec::new(), tol: None }
    }

    /// Also land exactly on each of `times` (sorted and clamped to `(0, t_end)`;
    /// duplicates within the landing tolerance are collapsed).
    pub fn with_snapshots(mut self, times: impl IntoIterator<Item = f64>) -> Self {
        let tol = self.tolerance();
        let mut v: Vec<f64> = times
            .into_iter()
            .filter(|t| t.is_finite() && *t > 0.0 && *t < self.t_end - tol)
            .collect();
        v.sort_by(|a, b| a.partial_cmp(b).expect("snapshot times are finite"));
        v.dedup_by(|a, b| (*a - *b).abs() <= tol);
        self.times = v;
        self
    }

    /// Override the landing tolerance (default [`TimeTarget::default_tol`]).
    ///
    /// Must stay comfortably above a few ulp of `t_end` or the final step can
    /// clamp to a `dt` too small to change `t` at all, which would spin forever.
    pub fn with_tolerance(mut self, tol: f64) -> Self {
        assert!(tol > 0.0 && tol.is_finite(), "landing tolerance must be positive and finite");
        self.tol = Some(tol);
        self
    }

    /// Default landing tolerance: 8 ulp of `max(|t_end|, 1)`.
    ///
    /// A clamped final step computes `dt = t_end - t` exactly in floating point,
    /// so `t + dt` lands within one ulp of `t_end`; 8 ulp leaves room for the
    /// MPI min-reduce and the integrator's accumulation without ever being large
    /// enough to swallow a real step (any `dt` the CFL produces is many orders
    /// larger).
    pub fn default_tol(t_end: f64) -> f64 {
        8.0 * f64::EPSILON * t_end.abs().max(1.0)
    }

    /// The landing tolerance in force.
    pub fn tolerance(&self) -> f64 {
        self.tol.unwrap_or_else(|| Self::default_tol(self.t_end))
    }

    /// The requested snapshot times actually in force (sorted, inside `(0, t_end)`).
    pub fn snapshot_times(&self) -> &[f64] {
        &self.times
    }

    /// Is the run finished at time `t`?
    pub fn is_complete(&self, t: f64) -> bool {
        t >= self.t_end - self.tolerance()
    }

    /// The next time the step must not step past, from time `t`: the next
    /// unreached snapshot time, else `t_end`.
    pub fn next_target(&self, t: f64) -> f64 {
        let tol = self.tolerance();
        self.times
            .iter()
            .copied()
            .find(|s| t < *s - tol)
            .unwrap_or(self.t_end)
            .min(self.t_end)
    }

    /// `dt` truncated so the step lands on [`next_target`](Self::next_target).
    /// A non-finite or non-positive `dt` is passed through untouched — the clamp
    /// is not the right place to paper over a broken timestep.
    // `!(dt > 0.0)` rather than `dt <= 0.0` on purpose: `NaN <= 0.0` is false, and a
    // NaN `dt` is exactly the case that must be passed through rather than clamped.
    // Same idiom, same reason, as the positivity scan's `!(rho > 0.0)`.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    pub fn clamp_dt(&self, t: f64, dt: f64) -> f64 {
        if !(dt > 0.0) || !dt.is_finite() {
            return dt;
        }
        let remaining = self.next_target(t) - t;
        if remaining > 0.0 && remaining < dt {
            remaining
        } else {
            dt
        }
    }
}

/// `PreUpdate`: truncate `SolverState::dt` so the step lands on the next target
/// time. Runs after the CFL system (`Setup`) and before the update, and only on
/// the first RK substage, so `dt` stays constant across a step's substages.
pub fn time_target_system(target: Res<TimeTarget>, mut sstate: ResMut<SolverState>) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    let t = sstate.time;
    sstate.dt = target.clamp_dt(t, sstate.dt);
}

/// Adds the [`TimeTarget`] resource and the clamp system. Add it *after* the
/// solver plugin; order of `add_plugins` does not matter for schedule-set
/// placement, but the resource must exist before `prepare()`.
pub struct TimeTargetPlugin {
    t_end: f64,
    times: Vec<f64>,
    tol: Option<f64>,
}

impl TimeTargetPlugin {
    pub fn new(t_end: f64) -> Self {
        Self { t_end, times: Vec::new(), tol: None }
    }
    pub fn with_snapshots(mut self, times: impl IntoIterator<Item = f64>) -> Self {
        self.times = times.into_iter().collect();
        self
    }
    pub fn with_tolerance(mut self, tol: f64) -> Self {
        self.tol = Some(tol);
        self
    }
    fn target(&self) -> TimeTarget {
        let mut t = TimeTarget::new(self.t_end);
        if let Some(tol) = self.tol {
            t = t.with_tolerance(tol);
        }
        t.with_snapshots(self.times.iter().copied())
    }
}

impl Plugin for TimeTargetPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.target());
        app.add_update_system(time_target_system, MeshScheduleSet::PreUpdate);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["time_target"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["time_integrator"]
    }
}

// ─── Driver ──────────────────────────────────────────────────────────────────

/// Is the run's [`TimeTarget`] reached? Panics if either resource is missing,
/// because a driver that asks this question without a target is a wiring bug.
pub fn time_target_reached(app: &App) -> bool {
    let target = app
        .get_resource_ref::<TimeTarget>()
        .expect("TimeTarget resource missing — add TimeTargetPlugin");
    let t = app
        .get_resource_ref::<SolverState>()
        .expect("SolverState resource missing — add IntegratorPlugin")
        .time;
    target.is_complete(t)
}

/// Substeps per completed step, read from the registered integrator, so a driver
/// never has to keep its own `n_sub` in step with the chosen integrator.
pub fn substeps_per_step(app: &App) -> usize {
    app.get_resource_ref::<TimeIntegratorResource>()
        .expect("TimeIntegratorResource missing — add IntegratorPlugin")
        .integrator()
        .n_substeps() as usize
}

/// Advance until the [`TimeTarget`] is reached. Returns the number of completed
/// steps.
///
/// Panics if a completed step fails to advance the clock (`dt` collapsed to zero
/// or non-finite). A stalled solver must fail loudly: spinning until the fleet's
/// wall-clock kill is how a run loses its whole record.
pub fn advance_to_time_target(app: &mut App) -> u64 {
    advance_to_time_target_with(app, |_| true)
}

/// [`advance_to_time_target`] with a hook called after every **completed** step.
/// Return `false` from the hook to stop early (a positivity tripwire, a
/// wall-clock cap); the hook's `false` is checked after the step, so it is also
/// "before the next step" — the cap is an upper bound on the loop either way.
// `!(t_after > t_before)` below: a NaN clock must trip the stall panic, and
// `NaN <= t_before` would not.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn advance_to_time_target_with(
    app: &mut App,
    mut after_step: impl FnMut(&mut App) -> bool,
) -> u64 {
    let n_sub = substeps_per_step(app);
    assert!(n_sub >= 1, "integrator reports {n_sub} substeps per step");
    let mut steps = 0u64;
    while !time_target_reached(app) {
        let t_before = app
            .get_resource_ref::<SolverState>()
            .expect("SolverState")
            .time;
        for _ in 0..n_sub {
            app.run();
        }
        steps += 1;
        let t_after = app
            .get_resource_ref::<SolverState>()
            .expect("SolverState")
            .time;
        if !(t_after > t_before) {
            let dt = app.get_resource_ref::<SolverState>().expect("SolverState").dt;
            panic!(
                "time stalled at t = {t_before:e} after {steps} steps (dt = {dt:e}): the run \
                 cannot reach its TimeTarget. Fix the timestep rather than looping forever."
            );
        }
        if !after_step(app) {
            break;
        }
    }
    steps
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clamps_only_the_landing_step() {
        let tt = TimeTarget::new(1.0);
        // Far from the target: untouched.
        assert_eq!(tt.clamp_dt(0.0, 0.3), 0.3);
        // The step that would overshoot is truncated to land exactly. The clamp
        // returns `target - t` *as computed in floating point*, so what there is
        // to assert is that expression, and that `t + dt` lands inside the
        // tolerance — not the decimal literal 0.1, which is not representable
        // and is not what `1.0 - 0.9` evaluates to.
        let dt = tt.clamp_dt(0.9, 0.3);
        assert_eq!(dt, 1.0 - 0.9);
        assert!((0.9 + dt - 1.0).abs() <= tt.tolerance());
        // Already at the target: nothing left, dt passes through (the driver's
        // completion test, not the clamp, ends the run).
        assert_eq!(tt.clamp_dt(1.0, 0.3), 0.3);
    }

    #[test]
    fn snapshot_times_are_sorted_filtered_and_landed_on_in_order() {
        let tt = TimeTarget::new(1.0).with_snapshots([0.5, 0.25, 1.0, -1.0, 2.0, 0.25]);
        // 1.0 == t_end, -1.0 and 2.0 outside (0, t_end), 0.25 deduped.
        assert_eq!(tt.snapshot_times(), &[0.25, 0.5]);
        assert_eq!(tt.next_target(0.0), 0.25);
        assert_eq!(tt.next_target(0.25), 0.5);
        assert_eq!(tt.next_target(0.5), 1.0);
        let dt = tt.clamp_dt(0.2, 0.3);
        assert_eq!(dt, 0.25 - 0.2); // the next target is the 0.25 snapshot
        assert!((0.2 + dt - 0.25).abs() <= tt.tolerance());
    }

    #[test]
    fn a_broken_dt_is_passed_through_not_papered_over() {
        let tt = TimeTarget::new(1.0);
        assert!(tt.clamp_dt(0.5, f64::NAN).is_nan());
        assert_eq!(tt.clamp_dt(0.5, 0.0), 0.0);
        assert_eq!(tt.clamp_dt(0.5, -1.0), -1.0);
    }

    #[test]
    fn walking_the_clamp_lands_on_every_target_to_round_off() {
        // A deliberately awkward constant dt that divides neither interval.
        let tt = TimeTarget::new(0.038).with_snapshots([0.01, 0.026]);
        let mut t = 0.0f64;
        let mut landed = Vec::new();
        let mut guard = 0;
        while !tt.is_complete(t) {
            let dt = tt.clamp_dt(t, 0.0031415926535);
            assert!(dt > 0.0, "clamp produced a non-advancing dt at t = {t:e}");
            t += dt;
            for s in tt.snapshot_times().iter().chain(std::iter::once(&tt.t_end)) {
                if (t - *s).abs() <= tt.tolerance() {
                    landed.push(*s);
                }
            }
            guard += 1;
            assert!(guard < 1000, "did not terminate");
        }
        assert_eq!(landed, vec![0.01, 0.026, 0.038]);
        assert!(
            (t - 0.038).abs() <= tt.tolerance(),
            "final time {t:.17e} missed 0.038 by more than {:e}",
            tt.tolerance()
        );
    }

    #[test]
    fn a_target_already_passed_is_skipped_not_revisited() {
        // The clamp holds no cursor: `next_target` is a pure function of `t`, so a
        // snapshot time already behind the clock can never pull `dt` backwards.
        let tt = TimeTarget::new(1.0).with_snapshots([0.25, 0.5]);
        assert_eq!(tt.next_target(0.25), 0.5);
        assert_eq!(tt.next_target(0.6), 1.0);
        assert_eq!(tt.clamp_dt(0.6, 0.1), 0.1);
    }
}
