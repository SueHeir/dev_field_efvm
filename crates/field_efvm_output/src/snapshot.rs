//! **Snapshots at requested times.** The output half of
//! [`field_efvm_solver::TimeTarget`]: the solver's clamp makes the step *land* on each
//! requested time; this plugin is what notices the landing and emits something.
//!
//! Two sinks, because the two things benchmarks actually do with an output time
//! are different:
//!
//! * [`SnapshotSink::Log`] accumulates one per-interior-cell scalar into the
//!   [`SnapshotLog`] resource, for a driver that plots or scores the series
//!   in-process (`bench_blast_waves` keeps density at the paper's eight published
//!   output times this way).
//! * [`SnapshotSink::Vtk`] writes `dir/<prefix>NNNN.vtk` per landing, for a case
//!   whose output is a field to look at.
//!
//! Recording happens in [`MeshScheduleSet::Output`] and only on a **completed**
//! step (`RkStage::First` after the update), so an RK3 substage never produces a
//! snapshot of a partially-advanced state.

use std::path::PathBuf;
use std::sync::Arc;

use field_efvm_eos::EosResource;
use field_efvm_solver::{RkStage, SolverState, TimeTarget};
use field_efvm_state::{CfdState, ConsVar};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

/// One recorded snapshot.
#[derive(Clone, Debug)]
pub struct Snapshot {
    /// The time that was **requested** (what a plot legend should say).
    pub t_requested: f64,
    /// The time the solver was actually at. Equal to `t_requested` to round-off
    /// when a [`TimeTarget`] is in force; recorded separately so that claim is
    /// checkable rather than assumed.
    pub t_actual: f64,
    /// Completed steps at the landing.
    pub step: u64,
    /// The extracted scalar over interior cells, in `i`-fastest (`k`-outer) order.
    pub values: Vec<f64>,
}

/// Snapshots collected by [`SnapshotSink::Log`], in time order.
#[derive(Default)]
pub struct SnapshotLog {
    pub taken: Vec<Snapshot>,
}

impl SnapshotLog {
    /// The largest `|t_actual - t_requested|` over every snapshot, or 0 if none.
    /// A benchmark can assert on this instead of trusting the clamp.
    pub fn worst_landing_error(&self) -> f64 {
        self.taken
            .iter()
            .map(|s| (s.t_actual - s.t_requested).abs())
            .fold(0.0, f64::max)
    }
}

/// What a landing emits.
#[derive(Clone)]
pub enum SnapshotSink {
    /// Append `extract(cell)` over the interior cells to [`SnapshotLog`].
    Log(Arc<dyn Fn(&ConsVar) -> f64 + Send + Sync>),
    /// Write a VTK file per landing: `dir/<prefix>{index:04}.vtk`.
    Vtk { dir: PathBuf, prefix: String },
}

impl SnapshotSink {
    /// Log the cell density — the usual choice for a 1-D shock-tube series.
    pub fn density() -> Self {
        SnapshotSink::Log(Arc::new(|u: &ConsVar| u.rho))
    }
    /// Log an arbitrary per-cell scalar.
    pub fn log(extract: impl Fn(&ConsVar) -> f64 + Send + Sync + 'static) -> Self {
        SnapshotSink::Log(Arc::new(extract))
    }
    /// Write a VTK file per landing.
    pub fn vtk(dir: impl Into<PathBuf>, prefix: impl Into<String>) -> Self {
        SnapshotSink::Vtk { dir: dir.into(), prefix: prefix.into() }
    }
}

/// Internal: the sink plus the cursor into [`TimeTarget::snapshot_times`].
struct SnapshotState {
    sink: SnapshotSink,
    /// Index of the next requested time not yet emitted.
    next: usize,
    /// How many files the VTK sink has written (its filename counter).
    written: usize,
}

/// `Output`: on a completed step, emit every requested snapshot time the clock
/// has now reached.
///
/// Normally exactly one time is reached per step — the clamp guarantees the step
/// lands on it — but the loop is written to drain all reached times so a run
/// *without* the clamp degrades to "emit late" rather than "silently skip".
fn snapshot_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    sstate: Res<SolverState>,
    target: Res<TimeTarget>,
    mut st: ResMut<SnapshotState>,
    mut log: ResMut<SnapshotLog>,
) {
    if sstate.rk_stage != RkStage::First {
        return; // mid-RK substage: the state is not a solution at any time
    }
    let tol = target.tolerance();
    let times = target.snapshot_times();
    let state = reg.expect::<CfdState>("CfdState not registered");
    let [ni, nj, nk] = mesh.dims();

    while st.next < times.len() && sstate.time >= times[st.next] - tol {
        let t_requested = times[st.next];
        match &st.sink {
            SnapshotSink::Log(extract) => {
                let mut values = Vec::with_capacity(ni * nj * nk);
                for k in 0..nk {
                    for j in 0..nj {
                        for i in 0..ni {
                            values.push(extract(&state.u[mesh.idx(i, j, k)]));
                        }
                    }
                }
                log.taken.push(Snapshot {
                    t_requested,
                    t_actual: sstate.time,
                    step: sstate.step,
                    values,
                });
            }
            SnapshotSink::Vtk { dir, prefix } => {
                let idx = st.written;
                if let Err(e) = std::fs::create_dir_all(dir) {
                    eprintln!("SnapshotPlugin: cannot create {}: {e}", dir.display());
                } else {
                    let path = dir.join(format!("{prefix}{idx:04}.vtk"));
                    match crate::write_vtk(
                        path.to_str().expect("snapshot path is valid UTF-8"),
                        &*mesh,
                        &state,
                        &*eos.0,
                    ) {
                        Ok(()) => st.written += 1,
                        Err(e) => eprintln!(
                            "SnapshotPlugin: failed to write {}: {e}",
                            path.display()
                        ),
                    }
                }
                log.taken.push(Snapshot {
                    t_requested,
                    t_actual: sstate.time,
                    step: sstate.step,
                    values: Vec::new(),
                });
            }
        }
        st.next += 1;
    }
}

/// Emits a snapshot at every time in the run's [`TimeTarget`].
///
/// The times come from the `TimeTarget`, not from the plugin, so there is exactly
/// one list in the app and the clamp and the writer cannot disagree about it.
/// Add [`field_efvm_solver::TimeTargetPlugin`] (or register a `TimeTarget` yourself)
/// first.
pub struct SnapshotPlugin<M: StructuredMesh = UniformMesh> {
    sink: SnapshotSink,
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> SnapshotPlugin<M> {
    pub fn new(sink: SnapshotSink) -> Self {
        Self { sink, _marker: std::marker::PhantomData }
    }
    /// Log the interior density at each requested time.
    pub fn density() -> Self {
        Self::new(SnapshotSink::density())
    }
}

impl<M: StructuredMesh> Plugin for SnapshotPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(SnapshotState { sink: self.sink.clone(), next: 0, written: 0 });
        app.add_resource(SnapshotLog::default());
        app.add_update_system(snapshot_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["snapshots"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh", "time_target"]
    }
}
