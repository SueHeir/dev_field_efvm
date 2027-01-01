//! The reduction shared by the CFL systems.

use std::any::TypeId;

use field_core::{FvMesh, Vec3};
use field_efvm_eos::Eos;
use field_efvm_state::{ConsVar, SolidMask};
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
/// The driver must report a run that recorded one as diverged, even if it recovers. A
/// checkpoint must save [`SolverState::on_unusable`] too: a run resumed without it forgets
/// the record and stops at the next unusable state.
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
    app.get_resource_ref::<SolverState>()?.unusable()
}

/// `value` measured on the flow of `app`, or NaN if that flow met an unusable state: most
/// of its cells can still be finite, but nothing measured on them is a result.
pub fn nan_if_unusable(app: &App, value: f64) -> f64 {
    if unusable_state(app).is_some() { f64::NAN } else { value }
}

impl SolverState {
    /// The first unusable state met, if this run records them.
    pub fn unusable(&self) -> Option<UnusableState> {
        match self.on_unusable {
            OnUnusableState::Record(first) => first,
            OnUnusableState::Stop => None,
        }
    }
}

/// The cell of the lowest rank that has one, on every rank. Collective.
fn share_cell(
    cell: Option<(Vec3, ConsVar)>,
    comm: &dyn CommBackend,
) -> Option<(Vec3, ConsVar)> {
    let mine = cell.map_or(f64::INFINITY, |_| f64::from(comm.rank()));
    let owner = comm.all_reduce_min_f64(mine);
    if owner.is_infinite() {
        return None;
    }
    let (x, u) = cell.filter(|_| mine == owner).unwrap_or(([0.0; 3], ConsVar::ZERO));
    let sum = |v: f64| comm.all_reduce_sum_f64(v);
    let u = ConsVar {
        rho: sum(u.rho),
        rho_u: sum(u.rho_u),
        rho_v: sum(u.rho_v),
        rho_w: sum(u.rho_w),
        rho_e: sum(u.rho_e),
    };
    Some((x.map(sum), u))
}

/// Whether the CFL systems can use a cell with sound speed `a` and CFL rate `lambda`.
#[inline]
fn usable(u: &ConsVar, a: f64, lambda: f64) -> bool {
    u.rho > 0.0 && a > 0.0 && lambda.is_finite()
}

/// The first unusable fluid cell in the order of `cells`, judged by its state alone.
pub fn first_unusable<M: FvMesh>(
    cells: impl IntoIterator<Item = usize>,
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &dyn Eos,
) -> Option<(Vec3, ConsVar)> {
    let bad = |&c: &usize| {
        let (a, [vx, vy, vz]) = (eos.sound_speed(&u[c]), u[c].velocity());
        !usable(&u[c], a, vx.abs() + vy.abs() + vz.abs() + a) && !mask.is_some_and(|m| m.solid[c])
    };
    cells.into_iter().find(bad).map(|c| (mesh.cell_centroid(c), u[c]))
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
    ///
    /// Solid cells count: the state of a wall or nozzle cell enters the fluxes of the gas beside
    /// it, and the exhaust of a nozzle is often the fastest state of all. Bodies move after the
    /// time step, in `PreHalo`, so state and mask are those of the last completed step.
    #[inline]
    pub fn add(
        &mut self,
        u: &ConsVar,
        a: f64,
        lambda: f64,
        solid: bool,
        at: impl FnOnce() -> Vec3,
    ) {
        if usable(u, a, lambda) {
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
        now.report_unusable(self.unusable, dt < 0.0, eos, comm);
        now.dt = comm.all_reduce_min_f64(usable);
    }
}

impl SolverState {
    /// Sets `dt`, after `scan` has looked for an unusable fluid cell among the owned ones.
    ///
    /// Treats one as a CFL-limited step does; collective. Under
    /// [`OnUnusableState::Record`] the step stays `dt`, and nothing is scanned once one is
    /// known.
    ///
    /// # Panics
    /// Under [`OnUnusableState::Stop`], on every rank, if any rank found an unusable fluid
    /// cell.
    pub fn set_fixed_step(
        &mut self,
        dt: f64,
        eos: &dyn Eos,
        comm: &dyn CommBackend,
        scan: impl FnOnce() -> Option<(Vec3, ConsVar)>,
    ) {
        self.dt = dt;
        let every = self.fixed_check_every;
        if every == 0 || !self.step.is_multiple_of(every) || self.unusable().is_some() {
            return;
        }
        let bad = scan();
        if comm.all_reduce_min_f64(if bad.is_some() { -1.0 } else { 1.0 }) < 0.0 {
            self.report_unusable(bad, true, eos, comm);
        }
    }

    /// Records or panics about a step without a usable time step. `mine` is the unusable
    /// cell of this rank, if it has one, and `any` is whether some rank has one.
    fn report_unusable(
        &mut self,
        mine: Option<(Vec3, ConsVar)>,
        any: bool,
        eos: &dyn Eos,
        comm: &dyn CommBackend,
    ) {
        let (step, time) = (self.step, self.time);
        if let OnUnusableState::Record(first) = &mut self.on_unusable {
            if first.is_none() {
                *first = Some(UnusableState { step, time, cell: mine });
                let cell = share_cell(mine, comm);
                if comm.rank() == 0 {
                    let what = cell.map_or("no cell has a wave speed".to_string(), |(x, u)| {
                        let p = eos.pressure(&u);
                        format!("rho = {:e}, p = {p:e} at x = {x:?}", u.rho)
                    });
                    eprintln!(
                        "unusable fluid state at step {step}, t = {time:e}: {what}; \
                         this run counts as diverged"
                    );
                }
            }
            return;
        }
        if let Some((x, u)) = mine {
            panic!(
                "no CFL time step: the fluid cell at x = {x:?} on rank {} has a non-finite or \
                 non-positive state (rho = {:e}, p = {:e}, {u:?})",
                comm.rank(),
                u.rho,
                eos.pressure(&u),
            );
        }
        assert!(
            !any,
            "no CFL time step: another rank owns a fluid cell with a non-finite or non-positive state",
        );
        panic!("no CFL time step: no owned cell on any rank has a wave speed");
    }
}
