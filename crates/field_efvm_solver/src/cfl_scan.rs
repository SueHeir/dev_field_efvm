//! The reduction shared by the CFL systems.

use std::any::TypeId;

use field_core::Vec3;
use field_efvm_eos::Eos;
use field_efvm_state::ConsVar;
use grass_app::App;
use grass_mpi::CommBackend;

use crate::SolverState;

/// The first unusable fluid state the CFL systems met.
#[derive(Clone, Copy, Debug)]
pub struct UnusableState {
    /// Completed steps when it was met.
    pub step: u64,
    /// Simulation time when it was met.
    pub time: f64,
    /// Centroid and state of the cell, on the ranks that own one.
    pub cell: Option<(Vec3, ConsVar)>,
}

/// What the CFL systems do about an unusable fluid state.
#[derive(Clone, Copy, Debug, Default)]
pub enum OnUnusableState {
    /// Panic on every rank.
    #[default]
    Stop,
    /// Keep the first one and continue on the time step of the usable cells, or an
    /// infinite one if there are none. No later result is valid.
    Record(Option<UnusableState>),
}

/// Lets a driver that reports blow-up as a result learn of an unusable fluid state
/// from [`unusable_state`] instead of a panic (see [`OnUnusableState::Record`]).
///
/// # Panics
/// If `app` has no [`SolverState`] yet; [`IntegratorPlugin`](crate::IntegratorPlugin)
/// adds it.
pub fn record_unusable_states(app: &mut App) {
    let cell = app
        .get_mut_resource(TypeId::of::<SolverState>())
        .expect("record_unusable_states needs SolverState: add IntegratorPlugin first");
    let mut resource = cell.borrow_mut();
    let state = resource.downcast_mut::<SolverState>().expect("SolverState");
    state.on_unusable = OnUnusableState::Record(None);
}

/// The first unusable state met since [`record_unusable_states`], the same step on
/// every rank.
pub fn unusable_state(app: &App) -> Option<UnusableState> {
    match app.get_resource_ref::<SolverState>()?.on_unusable {
        OnUnusableState::Record(first) => first,
        OnUnusableState::Stop => None,
    }
}

/// The largest CFL rate over owned cells, and the first fluid cell without one.
#[derive(Default)]
pub struct CflScan {
    lambda_max: f64,
    unusable: Option<(Vec3, ConsVar)>,
}

impl CflScan {
    /// Include one owned cell with sound speed `a` and CFL rate `lambda`.
    ///
    /// A fluid cell is unusable unless its density and sound speed are positive
    /// and its rate is finite; the sound speed is real and positive only for a
    /// positive pressure. A solid cell holds a mirror state and is never unusable.
    #[inline]
    pub fn add(
        &mut self,
        u: &ConsVar,
        a: f64,
        lambda: f64,
        solid: bool,
        at: impl FnOnce() -> Vec3,
    ) {
        if u.rho > 0.0 && a > 0.0 && lambda.is_finite() {
            self.lambda_max = self.lambda_max.max(lambda);
        } else if !solid && self.unusable.is_none() {
            self.unusable = Some((at(), *u));
        }
    }

    /// Sets `now.dt` to `cfl / lambda_max` over all ranks.
    ///
    /// # Panics
    /// Under [`OnUnusableState::Stop`], on every rank, if any rank found an unusable
    /// fluid cell or no rank found a usable cell.
    pub fn set_time_step(
        self,
        cfl: f64,
        eos: &dyn Eos,
        comm: &dyn CommBackend,
        now: &mut SolverState,
    ) {
        let usable = if self.lambda_max > 0.0 { cfl / self.lambda_max } else { f64::INFINITY };
        // A negative step cannot win a `min` by accident, so it carries the failure
        // to every rank in the reduction the step needs anyway.
        let dt = comm.all_reduce_min_f64(if self.unusable.is_some() { -1.0 } else { usable });
        now.dt = dt;
        if dt >= 0.0 && dt.is_finite() {
            return;
        }
        if let OnUnusableState::Record(first) = &mut now.on_unusable {
            let (step, time) = (now.step, now.time);
            first.get_or_insert(UnusableState { step, time, cell: self.unusable });
            now.dt = comm.all_reduce_min_f64(usable);
            return;
        }
        if let Some((x, u)) = self.unusable {
            panic!(
                "no CFL time step: the fluid cell at x = {x:?} on rank {} has a non-finite or \
                 non-positive state (rho = {:e}, p = {:e}, {u:?})",
                comm.rank(),
                u.rho,
                eos.pressure(&u),
            );
        }
        assert!(
            dt >= 0.0,
            "no CFL time step: another rank owns a fluid cell with a non-finite or non-positive state",
        );
        panic!("no CFL time step: no owned cell on any rank has a wave speed");
    }
}
