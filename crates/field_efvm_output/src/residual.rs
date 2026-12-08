//! Is it steady yet? The density-residual monitor.
//!
//! A steady-state run has no clock to stop at and no exact solution to compare
//! against mid-flight. What it has is the rate at which the solution stops
//! changing: the L2 norm of `Δρ` between two sampled states, `‖ρ(n) − ρ(n−k)‖₂`,
//! and how many **orders of magnitude** that has fallen since the first sample.
//! Kitamura & Shima's shock-robustness grading uses exactly this — their grade
//! `2` requires "at least three orders of (L2-norm of) density residual
//! reduction" — and `bench_carbuncle` reports it on every case.
//!
//! This is harvested from `bench_carbuncle`'s inline monitor, unchanged in
//! arithmetic:
//!
//! * the norm is **RMS**, `sqrt(Σ(Δρ)²/N)`, not the raw sum of squares, so a
//!   residual is comparable across resolutions;
//! * solid (immersed-body) cells contribute a constant `0.0` rather than their
//!   garbage interior state, so they cancel out of `Δρ` instead of adding a
//!   mesh-dependent floor — see [`fluid_density`];
//! * the reduction in orders is `log10(first/last)` over the samples actually
//!   taken, clamped away from zero by `f64::MIN_POSITIVE` so a converged-to-
//!   round-off case reports a huge number rather than an infinity, and `NaN`
//!   when fewer than two samples exist. `NaN` is the honest answer there: one
//!   sample is not a reduction.
//!
//! Nothing here gates anything. The residual is *evidence of steadiness*, and
//! `bench_carbuncle`'s README is explicit that it is reported and not gated,
//! because an immersed staircase body holds the global residual at a geometric
//! floor that is not a shock instability. A benchmark that wants to gate on it
//! must say so itself, with its own band.
//!
//! # Two ways in
//!
//! * [`DensityResidualMonitor`] on its own: a benchmark that drives `app.run()`
//!   by hand (and so already owns the step counter) calls [`fluid_density`] and
//!   [`DensityResidualMonitor::sample`] at whatever cadence it likes.
//! * [`ResidualProbePlugin`]: the same monitor wired into
//!   `MeshScheduleSet::Output` as a [`ResidualProbe`] resource, sampling once
//!   per **completed** step (not per RK substage). This is the form for a run
//!   loop that just calls `app.run()` in a `for`, which is every drag case.

use std::fmt::Write as _;
use std::marker::PhantomData;

use field_efvm_solver::{RkStage, SolverState};
use field_efvm_state::{CfdState, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

/// One residual sample: the step it was taken at and the RMS `Δρ` since the
/// previous sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResidualSample {
    pub step: u64,
    pub l2: f64,
}

/// Rolling RMS-`Δρ` monitor over a fixed set of cells.
///
/// Holds the previous sampled density field, so it costs one `Vec<f64>` the size
/// of the sampled cell set and nothing per step between samples.
#[derive(Debug, Clone, Default)]
pub struct DensityResidualMonitor {
    every: u64,
    prev: Vec<f64>,
    history: Vec<ResidualSample>,
}

impl DensityResidualMonitor {
    /// Sample every `every` completed steps. `every = 0` means "never due" —
    /// [`due`](Self::due) is then always false and only explicit
    /// [`sample`](Self::sample) calls record anything.
    pub fn new(every: u64) -> Self {
        Self { every, prev: Vec::new(), history: Vec::new() }
    }

    /// The configured cadence.
    pub fn every(&self) -> u64 {
        self.every
    }

    /// Is `step` a sampling step? A caller with extra cadence rules of its own
    /// (`bench_carbuncle` also samples the final step, whatever it is) ORs this
    /// with them and calls [`sample`](Self::sample) directly.
    pub fn due(&self, step: u64) -> bool {
        self.every > 0 && step.is_multiple_of(self.every)
    }

    /// Record `values` as the current field and return the RMS difference from
    /// the previous sample.
    ///
    /// `None` on the first sample (there is nothing to difference against) and
    /// whenever the cell count changes, which is what an AMR regrid looks like
    /// from here: the two fields are not the same vector space, so the only
    /// honest residual is no residual. The new field becomes the baseline either
    /// way, so the next sample is meaningful again.
    pub fn sample(&mut self, step: u64, values: &[f64]) -> Option<f64> {
        let out = if self.prev.len() == values.len() && !values.is_empty() {
            let mut s = 0.0;
            for (a, b) in values.iter().zip(self.prev.iter()) {
                s += (a - b) * (a - b);
            }
            let l2 = (s / values.len() as f64).sqrt();
            self.history.push(ResidualSample { step, l2 });
            Some(l2)
        } else {
            None
        };
        self.prev.clear();
        self.prev.extend_from_slice(values);
        out
    }

    /// Every sample taken, in order.
    pub fn history(&self) -> &[ResidualSample] {
        &self.history
    }

    /// Number of samples taken (differences recorded, not `sample` calls).
    pub fn len(&self) -> usize {
        self.history.len()
    }

    pub fn is_empty(&self) -> bool {
        self.history.is_empty()
    }

    /// The most recent residual, if any.
    pub fn latest(&self) -> Option<f64> {
        self.history.last().map(|s| s.l2)
    }

    /// Orders of magnitude of residual reduction, `log10(first/last)`.
    ///
    /// `NaN` with fewer than two samples: a single residual is a level, not a
    /// reduction, and reporting `0.0` there would read as "converged nowhere"
    /// rather than "not measured". Negative when the residual *grew*, which is
    /// the signal a carbuncle gives.
    pub fn orders(&self) -> f64 {
        if self.history.len() >= 2 {
            let first = self.history[0].l2.max(f64::MIN_POSITIVE);
            let last = self.history[self.history.len() - 1].l2.max(f64::MIN_POSITIVE);
            (first / last).log10()
        } else {
            f64::NAN
        }
    }

    /// The history as CSV, `step,l2_drho`, one row per sample.
    pub fn to_csv(&self) -> String {
        let mut s = String::from("step,l2_drho\n");
        for r in &self.history {
            let _ = writeln!(s, "{},{:.9e}", r.step, r.l2);
        }
        s
    }
}

/// Interior-cell density in `i`-fastest (`k`-outer) order, with solid cells
/// forced to `0.0`.
///
/// The zero is not a physical density; it is a *constant*, which is the point.
/// An immersed-body cell carries whatever the IBM last wrote there, and
/// differencing that between samples injects body-motion and image-point noise
/// into a norm that is supposed to measure the fluid going quiet. A constant
/// cancels exactly.
pub fn fluid_density<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    solid: Option<&SolidMask>,
) -> Vec<f64> {
    let [ni, nj, nk] = mesh.dims();
    let mut out = Vec::with_capacity(ni * nj * nk);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let blocked = solid.map(|m| m.solid[c]).unwrap_or(false);
                out.push(if blocked { 0.0 } else { state.u[c].rho });
            }
        }
    }
    out
}

/// Resource wrapper so a scheduled system can own the monitor.
pub struct ResidualProbe(pub DensityResidualMonitor);

/// `Output`: sample the residual once per completed step, at the probe's
/// cadence.
///
/// Gated on `rk_stage == First`, which is the solver's own "a full step just
/// finished" flag (`Rk3Integrator` returns to `First` only on the substep that
/// completes the step; `EulerIntegrator` completes every call). Without that
/// gate an RK3 run would difference mid-stage states against each other and
/// report a residual three times too dense and physically meaningless.
pub fn residual_probe_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    sstate: Res<SolverState>,
    mut probe: ResMut<ResidualProbe>,
) {
    if sstate.rk_stage != RkStage::First || sstate.step == 0 {
        return;
    }
    if !probe.0.due(sstate.step) {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask = reg.get::<SolidMask>();
    let values = fluid_density(&*mesh, &state, mask.as_deref());
    probe.0.sample(sstate.step, &values);
}

/// Adds a [`ResidualProbe`] and samples it every `every` completed steps.
///
/// Read-only with respect to the solution: it never writes `CfdState`, so adding
/// it to a case cannot move that case's numbers. Opt-in — no solver plugin pulls
/// it in.
pub struct ResidualProbePlugin<M: StructuredMesh> {
    every: u64,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> ResidualProbePlugin<M> {
    pub fn every(every: u64) -> Self {
        Self { every, _marker: PhantomData }
    }
}

impl<M: StructuredMesh> Plugin for ResidualProbePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(ResidualProbe(DensityResidualMonitor::new(self.every)));
        app.add_update_system(residual_probe_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["residual_probe"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "mesh", "solver"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::{Eos as _, IdealGas};
    use field_efvm_state::PrimVar;
    use field_core::{FieldData, FvMesh, UniformMesh, UniformMeshConfig};

    /// The norm is RMS over the sampled cells, and the first call has nothing to
    /// difference against.
    #[test]
    fn rms_of_a_known_delta() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut m = DensityResidualMonitor::new(10);
        assert_eq!(m.sample(10, &[1.0, 1.0, 1.0, 1.0]), None);
        assert!(m.is_empty());
        // deltas 3,4,0,0 → sqrt((9+16)/4) = 2.5
        let l2 = m.sample(20, &[4.0, 5.0, 1.0, 1.0]).expect("second sample differences");
        assert!((l2 - 2.5).abs() < 1e-15, "got {l2}");
        assert_eq!(m.len(), 1);
        assert_eq!(m.history()[0], ResidualSample { step: 20, l2 });
        assert_eq!(m.latest(), Some(l2));
    }

    /// Orders are log10(first/last) over the samples taken, and NaN — not 0 —
    /// when there is at most one.
    #[test]
    fn orders_is_log10_first_over_last() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut m = DensityResidualMonitor::new(1);
        assert!(m.orders().is_nan(), "no samples is not a reduction");
        m.sample(1, &[0.0]);
        assert!(m.orders().is_nan(), "one field is not even one sample");
        // Deltas of 1e-2 then 1e-5 on a single cell ⇒ RMS = the delta itself.
        m.sample(2, &[1e-2]);
        assert!(m.orders().is_nan(), "one sample is not a reduction");
        m.sample(3, &[1e-2 + 1e-5]);
        let o = m.orders();
        assert!((o - 3.0).abs() < 1e-9, "want 3 orders, got {o}");
    }

    /// A residual that grows reports negative orders rather than hiding it.
    #[test]
    fn growing_residual_reports_negative_orders() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut m = DensityResidualMonitor::new(1);
        m.sample(1, &[0.0]);
        m.sample(2, &[1e-6]);
        m.sample(3, &[1e-6 + 1e-3]);
        let o = m.orders();
        assert!(o < 0.0 && (o + 3.0).abs() < 1e-9, "want -3 orders, got {o}");
    }

    /// A cell-count change (an AMR regrid) yields no residual for that sample,
    /// and the next sample works off the new baseline.
    #[test]
    fn resize_breaks_the_difference_not_the_monitor() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut m = DensityResidualMonitor::new(1);
        m.sample(1, &[1.0, 1.0]);
        assert!(m.sample(2, &[1.0, 1.0]).is_some());
        assert!(m.sample(3, &[1.0, 1.0, 1.0]).is_none(), "4 cells vs 2 is not a residual");
        assert!(m.sample(4, &[1.0, 1.0, 1.0]).is_some());
        assert_eq!(m.len(), 2);
    }

    #[test]
    fn cadence_and_csv() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let m = DensityResidualMonitor::new(50);
        assert!(m.due(0) && m.due(50) && m.due(100));
        assert!(!m.due(49) && !m.due(51));
        assert!(!DensityResidualMonitor::new(0).due(0), "every=0 is never due");

        let mut m = DensityResidualMonitor::new(1);
        m.sample(1, &[0.0]);
        m.sample(2, &[0.25]);
        let csv = m.to_csv();
        assert_eq!(csv, "step,l2_drho\n2,2.500000000e-1\n", "got {csv:?}");
    }

    fn mesh_cfg() -> UniformMeshConfig {
        UniformMeshConfig {
            nx: 3,
            ny: 2,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    /// The mesh adapter walks interior cells i-fastest and forces solid cells to
    /// a constant, so a moving body's interior state cannot enter the norm.
    #[test]
    fn solid_cells_contribute_a_constant() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mesh = UniformMesh::from_config(&mesh_cfg());
        let eos = IdealGas::air();
        let mut state = CfdState::default();
        state.resize(mesh.n_cells_total());
        let mut mask = SolidMask::default();
        mask.resize(mesh.n_cells_total());
        for (n, c) in (0..3).flat_map(|i| (0..2).map(move |j| (i, j))).enumerate() {
            let cell = mesh.idx(c.0, c.1, 0);
            state.u[cell] = eos.prim_to_cons(&PrimVar::new(1.0 + n as f64, 0.0, 0.0, 0.0, 1e5, 348.0));
        }
        // Mark the (i=1, j=0) cell solid and give it a wild density.
        let solid_cell = mesh.idx(1, 0, 0);
        mask.solid[solid_cell] = true;
        state.u[solid_cell].rho = -7.0;

        let v = fluid_density(&mesh, &state, Some(&mask));
        assert_eq!(v.len(), 6, "one value per interior cell");
        assert_eq!(v[1], 0.0, "solid cell is masked to the constant");
        // i-fastest: index 1 is (i=1,j=0,k=0), index 3 is (i=0,j=1,k=0).
        assert_eq!(v[0], state.u[mesh.idx(0, 0, 0)].rho);
        assert_eq!(v[3], state.u[mesh.idx(0, 1, 0)].rho);

        // Without a mask the solid cell's own (nonphysical) density is reported.
        let v_nomask = fluid_density(&mesh, &state, None);
        assert_eq!(v_nomask[1], -7.0);
    }

    /// End-to-end through the scheduler: the probe samples once per **completed**
    /// step, so an RK3 run gets one sample per step and not one per substage.
    #[test]
    fn plugin_samples_completed_steps_only() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_solver::{
            CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig,
            SolverPlugin,
        };
        let eos = IdealGas::air();
        let init = move |x: field_core::Vec3| {
            // A non-uniform field so the residual is not identically zero.
            let s = 1.0 + 0.1 * (x[0] * 7.0).sin();
            eos.prim_to_cons(&PrimVar::new(s, 30.0, 0.0, 0.0, 100_000.0, 348.4))
        };

        let mut app = App::new();
        app.add_plugins(field_core::FieldDefaultPlugins { mesh: mesh_cfg() })
            .add_plugins(CfdStatePlugin::new(init))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
            .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig::default()))
            .add_plugins(ResidualProbePlugin::<UniformMesh>::every(1));
        app.prepare();
        // 3 substages per step ⇒ 12 runs is 4 completed steps.
        for _ in 0..12 {
            app.run();
        }
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        assert_eq!(ss.step, 4);
        let probe = app.get_resource_ref::<ResidualProbe>().unwrap();
        // Steps 1..=4 are due; step 1 has no predecessor ⇒ 3 differences.
        assert_eq!(probe.0.len(), 3, "history {:?}", probe.0.history());
        assert_eq!(
            probe.0.history().iter().map(|s| s.step).collect::<Vec<_>>(),
            vec![2, 3, 4]
        );
        assert!(probe.0.history().iter().all(|s| s.l2.is_finite()));
    }
}
