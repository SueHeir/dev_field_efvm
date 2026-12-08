//! Did the run do anything, and did it stay where it started?
//!
//! Three mesh-generic reductions over a [`CfdState`], used by every
//! verification gate in the repo and, until this module existed, written inline
//! in each of them:
//!
//! * [`max_rel_drift`] — worst per-component **relative** deviation from a
//!   reference state. The free-stream-preservation metric.
//! * [`totals`] — the five **volume-weighted conserved totals**
//!   `(mass, px, py, pz, energy)`. The discrete-conservation metric, and the
//!   `mass` column of every "did the closed box leak?" check.
//! * [`rho_stats`] — density min / max / mean, i.e. the **non-vacuity probe**.
//!   Every conservation identity in this repo is satisfied perfectly by a run
//!   that never left its initial uniform state, so a conservation number with
//!   no accompanying spread number is unfalsifiable.
//!
//! plus [`count_cells_beyond`], the absolute-tolerance cell counter
//! `examples/p4est_multirank` gates its cross-rank ghost exchange on, and
//! [`owned_cells`], the iterator all of them share.
//!
//! # Owned cells only, and why that is the whole point
//!
//! Every reduction here filters on [`FvMesh::is_local_cell`]. A halo cell is
//! another rank's copy of a cell that rank also sums, so including it
//! double-counts mass under MPI and silently makes a "conservation" number a
//! function of the partition. On a structured grid the owned cells are *not* a
//! contiguous prefix of the storage — they are interleaved with ghost layers —
//! so `c < n_local_cells()` is not a substitute. Getting this wrong is the
//! single most likely way to make a verification gate lie, which is why it is
//! written once here and unit-tested against a mesh with deliberately
//! non-contiguous ownership.
//!
//! # Determinism
//!
//! All four reductions visit cells in ascending index order and accumulate in a
//! plain `f64`. That is not an accident and must not be "improved" into a
//! parallel or pairwise sum: these functions back bitwise-reproducibility gates
//! (`examples/restart_determinism`) and side-by-side before/after comparisons,
//! both of which need the *same* rounding, not the *best* rounding.
//!
//! Nothing here reduces across ranks. The caller owns that, because the right
//! reduction differs per metric (`sum` for totals, `max` for drift) and the
//! comm backend is not in scope at this altitude.

use field_efvm_state::{CfdState, ConsVar};
use field_core::FvMesh;

/// Index of mass in a [`totals`] array.
pub const MASS: usize = 0;
/// Index of x-momentum in a [`totals`] array.
pub const MOMENTUM_X: usize = 1;
/// Index of y-momentum in a [`totals`] array.
pub const MOMENTUM_Y: usize = 2;
/// Index of z-momentum in a [`totals`] array.
pub const MOMENTUM_Z: usize = 3;
/// Index of total energy in a [`totals`] array.
pub const ENERGY: usize = 4;

/// Human-readable names of the five [`totals`] components, in order.
pub const TOTAL_NAMES: [&str; 5] = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy"];

/// Every **owned** cell index of `mesh`, in ascending order.
///
/// The one correct spelling of "the cells this rank is responsible for". See
/// the module docs for why the obvious `0..n_local_cells()` is wrong.
pub fn owned_cells<M: FvMesh>(mesh: &M) -> impl Iterator<Item = usize> + '_ {
    (0..mesh.n_cells_total()).filter(move |&c| mesh.is_local_cell(c))
}

/// Max relative per-component deviation of every owned cell from `u0`.
///
/// Each component is normalised by its own magnitude in `u0`, so the reference
/// state must have **every** component non-zero — a zero reference makes the
/// normalisation meaningless (and yields `inf` on any deviation, or `NaN` on
/// none). This is why `bench_verification`'s free-stream state has all three
/// velocity components non-zero and deliberately unaligned with the grid.
///
/// Returns `0.0` on a mesh with no owned cells; the caller is responsible for
/// proving the mesh was non-empty (that is what a `require` row is for).
pub fn max_rel_drift<M: FvMesh>(mesh: &M, state: &CfdState, u0: &ConsVar) -> f64 {
    let scale = [
        u0.rho.abs(),
        u0.rho_u.abs(),
        u0.rho_v.abs(),
        u0.rho_w.abs(),
        u0.rho_e.abs(),
    ];
    let mut worst = 0.0f64;
    for c in owned_cells(mesh) {
        let u = state.u[c];
        let d = [
            u.rho - u0.rho,
            u.rho_u - u0.rho_u,
            u.rho_v - u0.rho_v,
            u.rho_w - u0.rho_w,
            u.rho_e - u0.rho_e,
        ];
        for k in 0..5 {
            worst = worst.max(d[k].abs() / scale[k]);
        }
    }
    worst
}

/// How many owned cells deviate from `u0` by more than a **per-component
/// absolute** tolerance, returned as `f64` so it can go straight into an MPI
/// `all_reduce_sum_f64`.
///
/// A component whose tolerance is [`f64::INFINITY`] is not checked at all —
/// that is the documented way to say "this component is not part of this test",
/// and is what `examples/p4est_multirank` does for the two transverse momenta.
///
/// This is a *count*, not a magnitude, on purpose: the question it answers is
/// "did any cell anywhere move?", and the answer has to survive a global sum
/// across ranks, where a max would need a different reduction.
pub fn count_cells_beyond<M: FvMesh>(
    mesh: &M,
    state: &CfdState,
    u0: &ConsVar,
    tol: [f64; 5],
) -> f64 {
    let mut bad = 0.0f64;
    for c in owned_cells(mesh) {
        let u = state.u[c];
        let d = [
            u.rho - u0.rho,
            u.rho_u - u0.rho_u,
            u.rho_v - u0.rho_v,
            u.rho_w - u0.rho_w,
            u.rho_e - u0.rho_e,
        ];
        if (0..5).any(|k| d[k].abs() > tol[k]) {
            bad += 1.0;
        }
    }
    bad
}

/// Volume-weighted conserved totals `[mass, px, py, pz, energy]` over owned
/// cells.
///
/// These are the quantities a finite-volume scheme conserves exactly: interior
/// faces are scattered twice with opposite sign, so `Σ_c V_c du_c/dt`
/// telescopes to the boundary flux alone. Index with [`MASS`] … [`ENERGY`], and
/// name with [`TOTAL_NAMES`].
///
/// Returns all zeros on a mesh with no owned cells — which conserves perfectly
/// and proves nothing, so pair it with [`rho_stats`].
pub fn totals<M: FvMesh>(mesh: &M, state: &CfdState) -> [f64; 5] {
    let mut t = [0.0f64; 5];
    for c in owned_cells(mesh) {
        let v = mesh.cell_volume(c);
        let u = state.u[c];
        t[MASS] += u.rho * v;
        t[MOMENTUM_X] += u.rho_u * v;
        t[MOMENTUM_Y] += u.rho_v * v;
        t[MOMENTUM_Z] += u.rho_w * v;
        t[ENERGY] += u.rho_e * v;
    }
    t
}

/// Just the mass total — `totals(mesh, state)[MASS]`, spelled for the callers
/// that only ever wanted the one number.
///
/// Bit-identical to the array form: same cells, same order, same products.
pub fn total_mass<M: FvMesh>(mesh: &M, state: &CfdState) -> f64 {
    totals(mesh, state)[MASS]
}

/// `(min, max, mean)` density over owned cells — the non-vacuity probe.
///
/// A gate run on a state that never left its initial uniform value conserves
/// perfectly and proves nothing; this is the number that says whether anything
/// happened. Cell-count mean, deliberately **not** volume-weighted: it is a
/// normaliser for [`RhoStats::relative_spread`], not a physical average, and a
/// volume weighting would make the spread depend on the refinement pattern.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RhoStats {
    /// Smallest owned-cell density. `+inf` if there are no owned cells.
    pub min: f64,
    /// Largest owned-cell density. `-inf` if there are no owned cells.
    pub max: f64,
    /// Arithmetic mean over owned cells. `NaN` if there are no owned cells.
    pub mean: f64,
    /// How many owned cells went into the above.
    pub cells: usize,
}

impl RhoStats {
    /// `(max - min) / mean`: the dimensionless spread a non-vacuity
    /// `require` row is written against.
    ///
    /// `NaN` on an empty mesh and `0.0` on a uniform one — both of which fail
    /// any `spread > 0` precondition, which is the intended behaviour.
    pub fn relative_spread(&self) -> f64 {
        (self.max - self.min) / self.mean
    }
}

/// `(min, max, mean)` density over owned cells. See [`RhoStats`].
pub fn rho_stats<M: FvMesh>(mesh: &M, state: &CfdState) -> RhoStats {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut sum = 0.0;
    let mut n = 0.0;
    for c in owned_cells(mesh) {
        lo = lo.min(state.u[c].rho);
        hi = hi.max(state.u[c].rho);
        sum += state.u[c].rho;
        n += 1.0;
    }
    RhoStats {
        min: lo,
        max: hi,
        mean: sum / n,
        cells: n as usize,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_core::{Face, HaloPlan, Vec3};

    /// A hand-built `FvMesh` with explicit volumes and an explicit ownership
    /// mask, so the owned/ghost filter is testable without a solver, an `App`
    /// or MPI. Ownership is deliberately **non-contiguous** in the tests below:
    /// that is the failure mode `c < n_local_cells()` would hide.
    struct MockMesh {
        owned: Vec<bool>,
        volumes: Vec<f64>,
        plan: HaloPlan,
    }

    impl MockMesh {
        fn new(owned: &[bool], volumes: &[f64]) -> Self {
            assert_eq!(owned.len(), volumes.len());
            Self {
                owned: owned.to_vec(),
                volumes: volumes.to_vec(),
                plan: HaloPlan::empty(),
            }
        }
        /// `n` cells, all owned, all unit volume.
        fn all_owned(n: usize) -> Self {
            Self::new(&vec![true; n], &vec![1.0; n])
        }
    }

    impl FvMesh for MockMesh {
        fn n_local_cells(&self) -> usize {
            self.owned.iter().filter(|o| **o).count()
        }
        fn n_cells_total(&self) -> usize {
            self.owned.len()
        }
        fn is_local_cell(&self, c: usize) -> bool {
            self.owned[c]
        }
        fn cell_volume(&self, c: usize) -> f64 {
            self.volumes[c]
        }
        fn cell_centroid(&self, c: usize) -> Vec3 {
            [c as f64, 0.0, 0.0]
        }
        fn for_each_face(&self, _f: &mut dyn FnMut(&Face)) {}
        fn halo_plan(&self) -> &HaloPlan {
            &self.plan
        }
    }

    fn state(u: &[ConsVar]) -> CfdState {
        CfdState {
            u: u.to_vec(),
            rhs: vec![ConsVar::ZERO; u.len()],
            u0: u.to_vec(),
        }
    }

    fn cv(rho: f64) -> ConsVar {
        ConsVar::new(rho, 2.0 * rho, 3.0 * rho, 4.0 * rho, 5.0 * rho)
    }

    // ── owned_cells ──────────────────────────────────────────────────────────

    /// Owned cells are interleaved with ghosts, exactly as they are in FIELD's
    /// structured layout.
    #[test]
    fn owned_cells_skips_ghosts_wherever_they_sit() {
        let mesh = MockMesh::new(&[false, true, false, true, true, false], &[1.0; 6]);
        assert_eq!(owned_cells(&mesh).collect::<Vec<_>>(), vec![1, 3, 4]);
        assert_eq!(mesh.n_local_cells(), 3);
    }

    // ── max_rel_drift ────────────────────────────────────────────────────────

    #[test]
    fn max_rel_drift_is_zero_on_an_exactly_uniform_state() {
        let u0 = cv(1.225);
        let mesh = MockMesh::all_owned(8);
        let s = state(&vec![u0; 8]);
        assert_eq!(max_rel_drift(&mesh, &s, &u0), 0.0);
    }

    /// Each component is normalised by *its own* magnitude, so the worst
    /// **relative** deviation wins even when it is by far the smallest
    /// absolute one. An un-normalised max would report `1e-2` here.
    #[test]
    fn max_rel_drift_normalises_each_component_by_its_own_scale() {
        let u0 = ConsVar::new(1.0, 100.0, 100.0, 100.0, 1.0e5);
        let mesh = MockMesh::all_owned(3);
        let mut u = vec![u0; 3];
        u[0].rho += 1e-3; // abs 1e-3, relative 1e-3  <- the worst, relatively
        u[1].rho_u += 1e-2; // abs 1e-2, relative 1e-4
        u[2].rho_e += 1.0; // abs 1.0,  relative 1e-5
        let s = state(&u);
        let worst = max_rel_drift(&mesh, &s, &u0);
        assert!((worst - 1e-3).abs() < 1e-15, "got {worst:e}, want 1e-3");
    }

    /// The reduction must not see halo cells: a ghost that drifted is another
    /// rank's problem, and counting it would make the metric partition-dependent.
    #[test]
    fn max_rel_drift_ignores_ghost_cells() {
        let u0 = cv(1.0);
        let mesh = MockMesh::new(&[true, false, true], &[1.0; 3]);
        let mut u = vec![u0; 3];
        u[1].rho = 1.0e6; // a wildly wrong ghost
        let s = state(&u);
        assert_eq!(max_rel_drift(&mesh, &s, &u0), 0.0);
    }

    #[test]
    fn max_rel_drift_is_zero_with_no_owned_cells() {
        let mesh = MockMesh::new(&[false, false], &[1.0; 2]);
        let s = state(&[cv(9.0), cv(9.0)]);
        assert_eq!(max_rel_drift(&mesh, &s, &cv(1.0)), 0.0);
    }

    // ── count_cells_beyond ───────────────────────────────────────────────────

    #[test]
    fn count_cells_beyond_counts_owned_cells_outside_the_tolerance() {
        let u0 = ConsVar::new(1.0, 18.0, -7.0, 0.0, 1.0e5);
        let mesh = MockMesh::new(&[true, true, true, false], &[1.0; 4]);
        let mut u = vec![u0; 4];
        u[0].rho += 1e-8; // > 1e-9  -> counted
        u[1].rho += 1e-12; // < 1e-9 -> not counted
        u[3].rho += 1.0; // ghost     -> not counted
        let s = state(&u);
        let tol = [1e-9, 1e-6, f64::INFINITY, f64::INFINITY, 1e-3];
        assert_eq!(count_cells_beyond(&mesh, &s, &u0, tol), 1.0);
    }

    /// `f64::INFINITY` means "do not check this component" — the spelling
    /// `p4est_multirank` uses for the two momenta its gate does not cover.
    #[test]
    fn count_cells_beyond_ignores_components_with_infinite_tolerance() {
        let u0 = ConsVar::new(1.0, 18.0, -7.0, 0.0, 1.0e5);
        let mesh = MockMesh::all_owned(1);
        let mut u = vec![u0];
        u[0].rho_v = 1.0e9;
        u[0].rho_w = -1.0e9;
        let s = state(&u);
        let tol = [1e-9, 1e-6, f64::INFINITY, f64::INFINITY, 1e-3];
        assert_eq!(count_cells_beyond(&mesh, &s, &u0, tol), 0.0);
    }

    /// Each cell is counted at most once however many components moved.
    #[test]
    fn count_cells_beyond_counts_cells_not_components() {
        let u0 = ConsVar::new(1.0, 1.0, 1.0, 1.0, 1.0);
        let mesh = MockMesh::all_owned(2);
        let u = vec![ConsVar::new(5.0, 5.0, 5.0, 5.0, 5.0); 2];
        let s = state(&u);
        assert_eq!(count_cells_beyond(&mesh, &s, &u0, [1e-9; 5]), 2.0);
    }

    // ── totals ───────────────────────────────────────────────────────────────

    #[test]
    fn totals_are_volume_weighted_over_owned_cells_only() {
        // Cell 1 is a ghost carrying a huge density; cells 0 and 2 are owned
        // with different volumes.
        let mesh = MockMesh::new(&[true, false, true], &[2.0, 1.0, 0.5]);
        let s = state(&[cv(1.0), cv(1000.0), cv(3.0)]);
        let t = totals(&mesh, &s);
        // mass = 1*2 + 3*0.5
        assert_eq!(t[MASS], 1.0 * 2.0 + 3.0 * 0.5);
        assert_eq!(t[MOMENTUM_X], 2.0 * 1.0 * 2.0 + 2.0 * 3.0 * 0.5);
        assert_eq!(t[MOMENTUM_Y], 3.0 * 1.0 * 2.0 + 3.0 * 3.0 * 0.5);
        assert_eq!(t[MOMENTUM_Z], 4.0 * 1.0 * 2.0 + 4.0 * 3.0 * 0.5);
        assert_eq!(t[ENERGY], 5.0 * 1.0 * 2.0 + 5.0 * 3.0 * 0.5);
        assert_eq!(TOTAL_NAMES[MASS], "mass");
        assert_eq!(TOTAL_NAMES[ENERGY], "energy");
    }

    /// `total_mass` must be bit-identical to the array form, or the two spellings
    /// would give two different answers to "did the box leak?".
    #[test]
    fn total_mass_is_bit_identical_to_the_mass_component() {
        let mesh = MockMesh::new(&[true, true, false, true], &[0.3, 1.7, 2.0, 0.11]);
        let s = state(&[cv(1.1), cv(2.9), cv(7.0), cv(0.4)]);
        assert_eq!(
            total_mass(&mesh, &s).to_bits(),
            totals(&mesh, &s)[MASS].to_bits()
        );
    }

    #[test]
    fn totals_of_an_empty_mesh_are_zero() {
        let mesh = MockMesh::new(&[false], &[1.0]);
        let s = state(&[cv(5.0)]);
        assert_eq!(totals(&mesh, &s), [0.0; 5]);
    }

    // ── rho_stats ────────────────────────────────────────────────────────────

    #[test]
    fn rho_stats_reports_min_max_mean_over_owned_cells_only() {
        let mesh = MockMesh::new(&[true, true, false, true], &[1.0, 1.0, 1.0, 1.0]);
        let s = state(&[cv(1.0), cv(3.0), cv(99.0), cv(2.0)]);
        let r = rho_stats(&mesh, &s);
        assert_eq!(r.min, 1.0);
        assert_eq!(r.max, 3.0);
        assert_eq!(r.mean, 2.0);
        assert_eq!(r.cells, 3);
        assert_eq!(r.relative_spread(), 1.0);
    }

    /// The whole point of the probe: a uniform field has zero spread, so a
    /// `require(spread > 0)` row fails on a run that did nothing.
    ///
    /// The negated comparison is the assertion, not an accident: what is being
    /// pinned is that `spread > threshold` is **false**, which is the exact
    /// expression a caller's `require` row evaluates. `partial_cmp` would state
    /// something else.
    #[test]
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    fn rho_stats_spread_is_zero_on_a_uniform_field() {
        let mesh = MockMesh::all_owned(16);
        let s = state(&vec![cv(1.225); 16]);
        let r = rho_stats(&mesh, &s);
        assert_eq!(r.relative_spread(), 0.0);
        assert!(
            !(r.relative_spread() > 1e-3),
            "a uniform field must not satisfy a non-vacuity precondition"
        );
    }

    /// An empty mesh gives `NaN`, which also fails any `spread > x`
    /// precondition. It must not come back as a plausible-looking number.
    #[test]
    #[allow(clippy::neg_cmp_op_on_partial_ord)] // as above: the negation is the claim
    fn rho_stats_of_an_empty_mesh_is_not_a_plausible_number() {
        let mesh = MockMesh::new(&[false, false], &[1.0; 2]);
        let s = state(&[cv(1.0), cv(2.0)]);
        let r = rho_stats(&mesh, &s);
        assert_eq!(r.cells, 0);
        assert!(r.mean.is_nan());
        assert!(r.relative_spread().is_nan());
        assert!(!(r.relative_spread() > 0.5));
    }
}
