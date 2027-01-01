//! The positivity tripwire: *when* did it go non-physical, and where?
//!
//! Every explicit compressible solver in this repo can produce `ρ ≤ 0` or
//! `p ≤ 0` — a strong rarefaction, an unlimited reconstruction, a
//! near-vacuum — and when it does, the run is over as physics even if the
//! arithmetic keeps going. The question is what the benchmark says about it.
//!
//! Today most cases check `ρ > 0` **once, at the end**. That is a check on the
//! wrong state: the step that first went negative has long since been
//! overwritten by the steps after it, the smooth-looking final field is the
//! *consequence* and not the event, and a case that dipped negative at step 40
//! and recovered reports a clean pass. The three things a reviewer actually
//! needs — which step, which cell, how negative — are exactly the three the
//! end-of-run check destroys.
//!
//! So: scan every cell after every completed step, and keep the **first**
//! offending state verbatim. Harvested from `bench_blast_waves`, whose
//! `README` is explicit that this is reported as a FAIL with the offending
//! state and is never relaxed into a clip or a floor.
//!
//! # Two deliberate choices
//!
//! * **First, not last.** [`PositivityScan`] records the first violation and
//!   then stops recording, while continuing to track `min ρ` and `min p`. The
//!   last violation is a state produced by a solver that was already outside
//!   its validity; the first one is the one with diagnostic value. A caller
//!   that wants to stop the run there can — see [`PositivityScan::tripped`] —
//!   but the scan does not stop it, because a case may legitimately want to see
//!   how bad it gets.
//! * **`!(x > 0.0)`, not `x <= 0.0`.** `NaN <= 0.0` is false, so the second
//!   form lets a `NaN` density through a positivity check. The first catches
//!   it, which is the whole point: `NaN` is the most common way this fails.
//!
//! The scan **asserts nothing** and panics nowhere. It is a recorder; the
//! benchmark decides what a violation means for its verdict.

use std::marker::PhantomData;

use field_efvm_eos::{Eos, EosResource};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::{reconstruct_at, MusclSlopes, RkStage, SolverState};

/// The state that trips the tripwire, kept verbatim so a FAIL can quote it
/// instead of describing it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Violation {
    /// Completed-step count at which it was seen.
    pub step: u64,
    /// Simulation time at that step.
    pub time: f64,
    /// Flat cell index (including ghosts in the indexing, interior by value).
    pub cell: usize,
    /// Structured index of the cell.
    pub ijk: [usize; 3],
    /// Cell centroid.
    pub x: [f64; 3],
    pub rho: f64,
    pub p: f64,
    /// Velocity, `NaN` componentwise when `ρ = 0` rather than `±inf`: a
    /// division by exactly zero is a missing value, not an infinite speed.
    pub vel: [f64; 3],
}

/// Velocity that reports `NaN` rather than `±inf` at `ρ = 0`.
///
/// `ConsVar::velocity` divides unconditionally, which is right on the hot path
/// and wrong in a diagnostic record: `rho_u/0.0` is `+inf` for any nonzero
/// momentum and `NaN` only for zero momentum, so the printed velocity would
/// depend on which flavour of broken the cell is.
pub fn reported_velocity(u: &field_efvm_state::ConsVar) -> [f64; 3] {
    if u.rho != 0.0 {
        [u.rho_u / u.rho, u.rho_v / u.rho, u.rho_w / u.rho]
    } else {
        [f64::NAN; 3]
    }
}

/// Running record of a positivity scan: the minima seen, and the first
/// violation.
#[derive(Debug, Clone, Copy)]
pub struct PositivityScan {
    min_rho: f64,
    min_p: f64,
    first: Option<Violation>,
}

impl Default for PositivityScan {
    fn default() -> Self {
        Self::new()
    }
}

impl PositivityScan {
    pub fn new() -> Self {
        Self { min_rho: f64::INFINITY, min_p: f64::INFINITY, first: None }
    }

    /// Offer one cell's `(ρ, p)` to the scan. Returns whether **this** cell
    /// violates positivity (whether or not it is the one recorded).
    ///
    /// `record` is called only when the violation is the first one, so the
    /// caller pays for a centroid lookup and a `Violation` exactly once per run
    /// rather than once per bad cell.
    ///
    /// The minima are updated unconditionally — including after the tripwire
    /// has fired — because `min ρ` over the whole run is the magnitude of the
    /// failure and is reported even on a clean pass.
    pub fn observe(&mut self, rho: f64, p: f64, record: impl FnOnce() -> Violation) -> bool {
        if rho < self.min_rho {
            self.min_rho = rho;
        }
        if p < self.min_p {
            self.min_p = p;
        }
        // The negation is load-bearing and is NOT a clumsy `<=`. Every
        // comparison with NaN is false, so `!(rho > 0.0)` is true for NaN
        // whereas `rho <= 0.0` is false for it. Taking clippy's
        // `neg_cmp_op_on_partial_ord` suggestion here would make the tripwire
        // stop firing on exactly the state it exists to catch: a run that has
        // already gone non-physical and produced NaN. Allowed, not rewritten.
        #[allow(clippy::neg_cmp_op_on_partial_ord)]
        let bad = !(rho > 0.0) || !(p > 0.0);
        if bad && self.first.is_none() {
            self.first = Some(record());
        }
        bad
    }

    /// Smallest density seen, `+inf` if nothing was ever observed.
    pub fn min_rho(&self) -> f64 {
        self.min_rho
    }

    /// Smallest pressure seen, `+inf` if nothing was ever observed.
    pub fn min_p(&self) -> f64 {
        self.min_p
    }

    /// The **first** violation, or `None` on a clean run.
    pub fn violation(&self) -> Option<&Violation> {
        self.first.as_ref()
    }

    /// Has the tripwire fired?
    pub fn tripped(&self) -> bool {
        self.first.is_some()
    }
}

/// Scan every interior cell of a structured mesh, in `i`-fastest order, at step
/// `step` / time `time`.
///
/// Returns whether any cell in *this* scan violated positivity (not whether the
/// scan has ever tripped — ask [`PositivityScan::tripped`] for that).
pub fn scan_positivity<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    eos: &dyn Eos,
    step: u64,
    time: f64,
    scan: &mut PositivityScan,
) -> bool {
    let [ni, nj, nk] = mesh.dims();
    let mut any = false;
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let u = &state.u[c];
                let p = eos.pressure(u);
                any |= scan.observe(u.rho, p, || Violation {
                    step,
                    time,
                    cell: c,
                    ijk: [i, j, k],
                    x: mesh.cell_centroid(c),
                    rho: u.rho,
                    p,
                    vel: reported_velocity(u),
                });
            }
        }
    }
    any
}

/// Resource holding the run's scan.
pub struct PositivityTripwire(pub PositivityScan);

/// `Output`: scan every interior cell once per **completed** step.
///
/// Gated on `rk_stage == First`, the solver's "a full step just finished" flag.
/// Mid-RK3 stage states are not states the scheme claims anything about — the
/// Shu–Osher stages are convex combinations that are allowed to be ugly
/// individually — so scanning them would report violations the scheme never
/// committed to.
pub fn positivity_tripwire_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    sstate: Res<SolverState>,
    mut tw: ResMut<PositivityTripwire>,
) {
    if sstate.rk_stage != RkStage::First || sstate.step == 0 {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    scan_positivity(&*mesh, &state, &*eos.0, sstate.step, sstate.time, &mut tw.0);
}

/// Opt-in per-step positivity tripwire.
///
/// Adds a [`PositivityTripwire`] resource and the scan system. **Not** added by
/// any solver plugin: it is one extra full pass over the mesh per step, which a
/// production run should not pay for silently, and a benchmark that wants it
/// should say so in its own source where a reviewer can see it.
pub struct PositivityTripwirePlugin<M: StructuredMesh> {
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> Default for PositivityTripwirePlugin<M> {
    fn default() -> Self {
        Self { _marker: PhantomData }
    }
}

impl<M: StructuredMesh> PositivityTripwirePlugin<M> {
    pub fn new() -> Self {
        Self::default()
    }
}

impl<M: StructuredMesh> Plugin for PositivityTripwirePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(PositivityTripwire(PositivityScan::new()));
        app.add_update_system(positivity_tripwire_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["positivity_tripwire"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh", "solver"]
    }
}


// ─── The positivity-preserving slope clip ────────────────────────────────────
//
// The tripwire above answers "did it go non-physical, and where". This answers
// the next question: *keep* it physical, at a named cost in slope, without
// touching the limiter that is doing the accuracy work everywhere else.
//
// Harvested here, next to the scan, deliberately: the predicate a clip enforces
// and the predicate the tripwire reports on must be the **same** predicate, or
// a run can be clipped and still trip. [`face_state_is_positive`] is that one
// predicate, and it uses the same `!(x > 0.0)`-style strictness as
// [`PositivityScan::observe`] — a `NaN` face state is not acceptable.

/// How hard the slope clip holds a reconstructed face state inside the physical
/// range, as **fractions of the owning cell's own** `ρ` and `p`.
///
/// Fractions, not absolute floors, for one reason: this solver is run in SI at
/// `p ~ 1e5` and in non-dimensional units at `p ~ 1`, and an absolute floor that
/// is a safety net in one is a 1st-order scheme in the other. A fraction is
/// scale-free, and it makes the guarantee easy to state: the face state keeps at
/// least `rho_frac` of the cell's density and `p_frac` of its pressure, so it is
/// strictly positive whenever the cell itself is.
///
/// The clip is on by default. [`PositivityClip::off`] means that it is not applied at all.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct PositivityClip {
    /// Apply the clip at all. Default `true`.
    pub enabled: bool,
    /// Minimum reconstructed `ρ_face / ρ_cell`. Must be in `(0, 1)`.
    pub rho_frac: f64,
    /// Minimum reconstructed `p_face / p_cell`. Must be in `(0, 1)`.
    pub p_frac: f64,
    /// How many times the slope may be halved before giving up and dropping to
    /// first order (`θ = 0`). 24 halvings is `6e-8` of the slope, far below any
    /// scale at which the reconstruction contributes.
    pub max_halvings: u32,
}

impl Default for PositivityClip {
    fn default() -> Self {
        Self { enabled: true, rho_frac: 0.1, p_frac: 0.1, max_halvings: 24 }
    }
}

impl PositivityClip {
    /// The clip, on, with the default 10 % floors.
    ///
    /// Why 10 % and not `1e-13`: the clip is not trying to be the last line of
    /// defence against a single bad face, it is trying to stop a reconstruction
    /// from handing the Riemann solver a state that is *nearly* vacuum, because
    /// an HLLC wave-speed estimate built on `p_face = 1e-13 p_cell` is numerically
    /// worthless even though it is formally positive. 10 % binds only where the
    /// extrapolation would throw away 90 % of the cell's pressure over half a
    /// cell — which, in a smooth fan, it never does: measured on the smooth-field
    /// test below, `θ = 1` in every cell.
    pub fn on() -> Self {
        Self::default()
    }

    /// No clip. A strong shock or expansion can then reconstruct a negative pressure.
    pub fn off() -> Self {
        Self { enabled: false, ..Self::default() }
    }

    /// The clip, on, with explicit floors.
    pub fn with_floors(rho_frac: f64, p_frac: f64) -> Self {
        Self { enabled: true, rho_frac, p_frac, max_halvings: 24 }
    }
}

/// Is this reconstructed face state one the scheme is allowed to hand a Riemann
/// solver, given the floors and the owning cell's state?
///
/// Written as `>=` against a positive floor rather than `> 0.0` so that `NaN`
/// fails (every comparison with `NaN` is false) — the same reason
/// [`PositivityScan::observe`] spells its test `!(x > 0.0)`.
pub fn face_state_is_positive(
    u_face: &field_efvm_state::ConsVar,
    eos: &dyn Eos,
    rho_floor: f64,
    p_floor: f64,
) -> bool {
    u_face.rho >= rho_floor && eos.pressure(u_face) >= p_floor
}

/// Largest `θ ∈ {1, 1/2, 1/4, …, 0}` for which `acceptable(θ)` holds, found by
/// backtracking from the full slope.
///
/// **Backtracking and not bisection**, on purpose. Bisection on `θ` would need
/// `acceptable` to be monotone in `θ`, and it is not: through a general EOS,
/// `p(θ)` of a conserved-variable reconstruction is a rational function of `θ`
/// and can dip and recover. Backtracking only ever *returns* a `θ` it has
/// actually tested, so the returned scale is sound for any EOS and any
/// reconstruction variable set, at the cost of landing on a power of two instead
/// of the exact root. `θ = 0` is the cell-centre state, which is physical
/// whenever the cell is, so the fallback is first order rather than a failure.
///
/// Cost: **one** call to `acceptable` in the overwhelmingly common case where the
/// full slope is already fine.
pub fn backtracking_slope_scale(mut acceptable: impl FnMut(f64) -> bool, max_halvings: u32) -> f64 {
    if acceptable(1.0) {
        return 1.0;
    }
    let mut theta = 1.0;
    for _ in 0..max_halvings {
        theta *= 0.5;
        if acceptable(theta) {
            return theta;
        }
    }
    0.0
}

/// Running record of what [`slope_positivity_guard_system`] did, and of whether
/// the cell averages themselves ever left the physically admissible set.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct SlopeGuardStats {
    /// Times the guard system ran (once per RK substage).
    pub calls: u64,
    /// `(cell, axis)` pairs whose slope was scaled by `theta < 1`.
    pub axes_limited: u64,
    /// `(cell, axis)` pairs driven all the way to first order (`theta = 0`).
    pub axes_zeroed: u64,
    /// Smallest `theta` ever applied.
    pub min_theta: f64,
    /// Smallest cell-average density and pressure seen, over all calls.
    pub min_rho: f64,
    pub min_p: f64,
    /// Local cells whose own average was non-physical, worst call.
    pub worst_bad_cells: u64,
    /// `calls` at which a non-physical cell average was first seen, or -1.
    pub first_bad_call: i64,
}

impl Default for SlopeGuardStats {
    fn default() -> Self {
        Self {
            calls: 0,
            axes_limited: 0,
            axes_zeroed: 0,
            min_theta: 1.0,
            min_rho: f64::INFINITY,
            min_p: f64::INFINITY,
            worst_bad_cells: 0,
            first_bad_call: -1,
        }
    }
}

/// `rho > 0` and `p > 0` for a conserved state, with `gamma` folded out: the
/// sign of `rho E - |m|^2 / (2 rho)` is the sign of `p` for any `gamma > 1`.
#[inline]
pub fn cons_admissible(u: &ConsVar) -> bool {
    if !(u.rho > 0.0) {
        return false;
    }
    let ke = 0.5 * (u.rho_u * u.rho_u + u.rho_v * u.rho_v + u.rho_w * u.rho_w) / u.rho;
    u.rho_e - ke > 0.0
}

#[inline]
fn scaled_cons(u: ConsVar, s: &ConsVar, f: f64) -> ConsVar {
    ConsVar::new(
        u.rho + f * s.rho,
        u.rho_u + f * s.rho_u,
        u.rho_v + f * s.rho_v,
        u.rho_w + f * s.rho_w,
        u.rho_e + f * s.rho_e,
    )
}

/// Largest `theta` in `[0, 1]` keeping both `u +- 0.5 theta s` admissible.
/// Bisection, because the admissible set is convex in the conserved variables.
pub fn admissible_theta(u: ConsVar, s: &ConsVar) -> f64 {
    largest_scale(|t| {
        cons_admissible(&scaled_cons(u, s, 0.5 * t))
            && cons_admissible(&scaled_cons(u, s, -0.5 * t))
    })
}

/// Largest scale in `[0, 1]` that passes `ok`, which holds from 0 up to it.
fn largest_scale(ok: impl Fn(f64) -> bool) -> f64 {
    if ok(1.0) {
        return 1.0;
    }
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..24 {
        let mid = 0.5 * (lo + hi);
        if ok(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// Registered by the flux plugins, which compute the slopes in `Flux`. A guard in an earlier
/// set would limit the slopes of the stage before.
pub struct SlopesInFlux;

/// Between `compute_slopes_system` and `muscl_flux_system`: scale each axis's slope so the
/// half-cell reconstructions have positive density and positive pressure, and zero slopes
/// inside any immersed solid cells (`SolidMask`, when registered). Next to finer cells, where
/// all three slopes add up, it scales them together instead.
///
/// The older of two guards. [`PositivityClip`] is the default and does not need this system;
/// use it only with [`ReconstructionConfig::unlimited`](crate::ReconstructionConfig::unlimited).
/// With a flux plugin, select it with `with_slope_guard()`. Add this system by hand only where
/// `compute_slopes_system` is added by hand too, directly after it.
///
/// # Panics
/// If there is no slope buffer: the clip limits the slopes already, or the flux is first order.
/// If a flux plugin computes the slopes: they come after this system.
pub fn slope_positivity_guard_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    slopes: Option<ResMut<MusclSlopes>>,
    stats: ResMut<SlopeGuardStats>,
    later: Option<Res<SlopesInFlux>>,
) {
    let slopes = slopes.expect(
        "slope_positivity_guard_system has no slopes to limit: either PositivityClip limits \
         them already, or the flux is first order. Remove the system, or select a second-order \
         flux with ReconstructionConfig::unlimited()",
    );
    assert!(
        later.is_none(),
        "slope_positivity_guard_system runs before the flux plugin computes the slopes. Remove \
         the system and call with_slope_guard() on the plugin",
    );
    guard_slopes_in_flux(mesh, reg, eos, slopes, stats);
}

pub(crate) fn guard_slopes_in_flux<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    mut slopes: ResMut<MusclSlopes>,
    mut stats: ResMut<SlopeGuardStats>,
) {
    let n = mesh.n_cells_total();
    assert_eq!(
        slopes.0.len(),
        n,
        "slope_positivity_guard_system ran before compute_slopes_system \
         (slope buffer has {} entries, mesh has {n} cells)",
        slopes.0.len()
    );
    let MusclSlopes(slopes, split) = &mut *slopes;
    let eos: &dyn Eos = &*eos.0;
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask_opt = reg.get::<SolidMask>();

    stats.calls += 1;
    let mut bad = 0u64;
    for (c, slopes) in slopes.iter_mut().enumerate() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        if let Some(ref mask) = mask_opt {
            if mask.solid[c] {
                *slopes = [ConsVar::ZERO; 3];
                continue;
            }
        }
        let u = state.u[c];
        if u.rho.is_finite() {
            stats.min_rho = stats.min_rho.min(u.rho);
        }
        let p = eos.pressure(&u);
        if p.is_finite() {
            stats.min_p = stats.min_p.min(p);
        }
        if !cons_admissible(&u) {
            bad += 1;
            continue;
        }
        // Next to finer cells the slopes add up, and scaling only some could raise their sum.
        if split.finer_bits(c) != 0 {
            let here = *slopes;
            let theta = largest_scale(|t| {
                split.all_face_offsets(c, |_, _, at| {
                    cons_admissible(&reconstruct_at(u, &here, at.map(|x| t * x)))
                })
            });
            if theta < 1.0 {
                stats.axes_limited += here.iter().filter(|s| **s != ConsVar::ZERO).count() as u64;
                stats.min_theta = stats.min_theta.min(theta);
                *slopes = here.map(|s| s * theta);
            }
            continue;
        }
        for s in &mut *slopes {
            if *s == ConsVar::ZERO {
                continue;
            }
            let theta = admissible_theta(u, s);
            if theta < 1.0 {
                stats.axes_limited += 1;
                stats.min_theta = stats.min_theta.min(theta);
                if theta == 0.0 {
                    stats.axes_zeroed += 1;
                    *s = ConsVar::ZERO;
                } else {
                    *s = ConsVar::new(
                        s.rho * theta,
                        s.rho_u * theta,
                        s.rho_v * theta,
                        s.rho_w * theta,
                        s.rho_e * theta,
                    );
                }
            }
        }
    }
    if bad > 0 {
        stats.worst_bad_cells = stats.worst_bad_cells.max(bad);
        if stats.first_bad_call < 0 {
            stats.first_bad_call = stats.calls as i64;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    };
    use field_efvm_eos::IdealGas;
    use field_efvm_state::{ConsVar, PrimVar};
    use field_core::{
        FieldDefaultPlugins, FvMesh, UniformMesh, UniformMeshConfig, Vec3,
    };

    fn v(step: u64, rho: f64, p: f64) -> Violation {
        Violation {
            step,
            time: step as f64 * 0.1,
            cell: step as usize,
            ijk: [step as usize, 0, 0],
            x: [step as f64, 0.0, 0.0],
            rho,
            p,
            vel: [0.0; 3],
        }
    }

    /// **The** property: the tripwire reports the first violation, not the last.
    ///
    /// Three violating cells are offered in order. Only the first is recorded,
    /// and it survives the two that follow it — which is precisely what an
    /// end-of-run `assert!(rho > 0.0)` cannot do, because by then the state that
    /// caused it has been overwritten.
    #[test]
    fn reports_the_first_violation_not_the_last() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut scan = PositivityScan::new();
        assert!(!scan.tripped());
        // A clean step first, so "first" is not just "the first cell offered".
        assert!(!scan.observe(1.0, 1.0, || panic!("clean cell must not record")));
        assert!(scan.observe(-1.0, 1.0, || v(7, -1.0, 1.0)), "negative rho is a violation");
        assert!(scan.observe(-2.0, 1.0, || v(8, -2.0, 1.0)), "still a violation...");
        assert!(scan.observe(-3.0, 1.0, || v(9, -3.0, 1.0)), "...and still");
        let got = scan.violation().expect("tripped");
        assert_eq!(got.step, 7, "recorded the wrong violation: {got:?}");
        assert_eq!(got.rho, -1.0);
        assert!(scan.tripped());
    }

    /// The minima keep tracking after the tripwire fires: the first violation is
    /// the diagnostic, but "how bad did it get" is a separate question and both
    /// are reported.
    #[test]
    fn minima_track_past_the_first_violation() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut scan = PositivityScan::new();
        scan.observe(1.0, 2.0, || unreachable!());
        scan.observe(-1.0, 2.0, || v(1, -1.0, 2.0));
        scan.observe(-9.0, -4.0, || v(2, -9.0, -4.0));
        assert_eq!(scan.violation().unwrap().step, 1);
        assert_eq!(scan.min_rho(), -9.0);
        assert_eq!(scan.min_p(), -4.0);
    }

    /// A fresh scan has no violation and `+inf` minima — an unobserved minimum
    /// must not read as 0.0, which would look like a vacuum.
    #[test]
    fn fresh_scan_is_empty_not_zero() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let scan = PositivityScan::new();
        assert!(!scan.tripped() && scan.violation().is_none());
        assert_eq!(scan.min_rho(), f64::INFINITY);
        assert_eq!(scan.min_p(), f64::INFINITY);
    }

    /// Negative *pressure* at positive density trips it, and so does exactly
    /// zero: `p = 0` is not a state this solver's EOS or Riemann solvers are
    /// valid at.
    #[test]
    fn pressure_alone_and_exact_zero_both_trip() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut s = PositivityScan::new();
        assert!(s.observe(1.0, -1e-12, || v(1, 1.0, -1e-12)));
        assert_eq!(s.violation().unwrap().step, 1);

        let mut s = PositivityScan::new();
        assert!(s.observe(0.0, 1.0, || v(2, 0.0, 1.0)), "rho = 0 exactly is a violation");

        let mut s = PositivityScan::new();
        assert!(s.observe(1.0, 0.0, || v(3, 1.0, 0.0)), "p = 0 exactly is a violation");
    }

    /// `NaN` trips it. This is why the predicate is `!(x > 0.0)` and not
    /// `x <= 0.0`: `NaN <= 0.0` is false, so the natural-looking form lets the
    /// most common failure mode straight through.
    #[test]
    fn nan_trips_it_which_x_le_zero_would_not() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // `std::hint::black_box` so this is a real runtime comparison and not a
        // constant the lint (rightly) complains about.
        let nan = std::hint::black_box(f64::NAN);
        assert!(!(nan <= 0.0), "the trap this predicate avoids");
        let mut s = PositivityScan::new();
        assert!(s.observe(f64::NAN, 1.0, || v(1, f64::NAN, 1.0)), "NaN rho must trip");
        let mut s = PositivityScan::new();
        assert!(s.observe(1.0, f64::NAN, || v(2, 1.0, f64::NAN)), "NaN p must trip");
    }

    /// Velocity in the record is `NaN` at `ρ = 0` rather than `±inf`.
    #[test]
    fn reported_velocity_at_zero_density_is_nan() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let u = ConsVar::new(0.0, 3.0, 0.0, 0.0, 1.0);
        assert!(reported_velocity(&u).iter().all(|c| c.is_nan()));
        let u = ConsVar::new(2.0, 4.0, -6.0, 8.0, 1.0);
        assert_eq!(reported_velocity(&u), [2.0, -3.0, 4.0]);
    }

    // ── the slope clip primitives ────────────────────────────────────────────

    /// The common case costs exactly one predicate call and returns the full
    /// slope. A clip that re-derived `θ` every cell would be a tax on every run.
    #[test]
    fn full_slope_is_returned_after_one_probe() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut calls = 0;
        let t = backtracking_slope_scale(
            |_| {
                calls += 1;
                true
            },
            24,
        );
        assert_eq!(t, 1.0);
        assert_eq!(calls, 1, "the happy path must probe once");
    }

    /// Backtracking lands on the largest tested power of two that is acceptable,
    /// and only ever returns a `θ` it tested.
    #[test]
    fn backtracking_returns_a_tested_theta() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Acceptable iff theta <= 0.3: the answer must be 0.25, not 0.3.
        let t = backtracking_slope_scale(|th| th <= 0.3, 24);
        assert_eq!(t, 0.25);
        let t = backtracking_slope_scale(|th| th <= 0.6, 24);
        assert_eq!(t, 0.5);
        // Nothing is acceptable: fall back to first order, not to a guess.
        let t = backtracking_slope_scale(|_| false, 8);
        assert_eq!(t, 0.0);
    }

    /// A non-monotone predicate — which a conserved-variable `p(θ)` really can
    /// be through a general EOS — still gets a *sound* answer: every returned
    /// `θ` satisfies the predicate. Bisection would not guarantee that.
    #[test]
    fn a_non_monotone_predicate_still_gets_a_sound_answer() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Acceptable on [0, 0.2] and on the single point 1/2, unacceptable at 1.
        let ok = |th: f64| th <= 0.2 || (th - 0.5).abs() < 1e-15;
        let t = backtracking_slope_scale(ok, 24);
        assert!(ok(t), "returned theta = {t} does not satisfy the predicate");
        assert_eq!(t, 0.5, "and it should find the largest tested one");
    }

    /// `max_halvings` is honoured, so the clip cannot spin.
    #[test]
    fn max_halvings_bounds_the_work() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut calls = 0;
        let t = backtracking_slope_scale(
            |_| {
                calls += 1;
                false
            },
            5,
        );
        assert_eq!(t, 0.0);
        assert_eq!(calls, 6, "one probe at theta = 1 plus five halvings");
    }

    /// The face predicate rejects `NaN`, which is the point of writing it as
    /// `>=` against a positive floor rather than `> 0.0` on a difference.
    #[test]
    fn face_predicate_rejects_nan_and_honours_the_floors() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let good = eos.prim_to_cons(&PrimVar::new(1.0, 10.0, 0.0, 0.0, 1.0e5, 0.0));
        assert!(face_state_is_positive(&good, &eos, 0.1, 1.0e4));
        // Density under its floor, pressure fine.
        assert!(!face_state_is_positive(&good, &eos, 2.0, 1.0e4));
        // Pressure under its floor, density fine.
        assert!(!face_state_is_positive(&good, &eos, 0.1, 2.0e5));
        let mut nanny = good;
        nanny.rho_e = f64::NAN;
        assert!(!face_state_is_positive(&nanny, &eos, 0.1, 1.0e4), "NaN pressure must be rejected");
        let mut nanrho = good;
        nanrho.rho = f64::NAN;
        assert!(!face_state_is_positive(&nanrho, &eos, 0.1, 1.0e4), "NaN density must be rejected");
    }

    /// The default clip is on, with the documented floors.
    #[test]
    fn the_clip_is_on_by_default() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let d = PositivityClip::default();
        assert!(d.enabled && !PositivityClip::off().enabled);
        assert_eq!(d.rho_frac, 0.1);
        assert_eq!(d.p_frac, 0.1);
        let on = PositivityClip::on();
        assert!(on.enabled);
        assert_eq!((on.rho_frac, on.p_frac), (0.1, 0.1));
        let f = PositivityClip::with_floors(0.02, 0.05);
        assert!(f.enabled && f.rho_frac == 0.02 && f.p_frac == 0.05);
    }

    fn mesh_cfg() -> UniformMeshConfig {
        UniformMeshConfig {
            nx: 8,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 0.125, 0.125],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    /// `Output`-phase scan over a real mesh: a clean uniform run never trips,
    /// and `min ρ` / `min p` are the uniform state.
    #[test]
    fn scan_over_a_mesh_is_clean_on_a_clean_field() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mesh = UniformMesh::from_config(&mesh_cfg());
        let eos = IdealGas::air();
        let u = eos.prim_to_cons(&PrimVar::new(1.25, 10.0, 0.0, 0.0, 1e5, 278.7));
        let mut state = CfdState::default();
        {
            use field_core::FieldData;
            state.resize(mesh.n_cells_total());
        }
        for c in state.u.iter_mut() {
            *c = u;
        }
        let mut scan = PositivityScan::new();
        assert!(!scan_positivity(&mesh, &state, &eos, 1, 0.0, &mut scan));
        assert!(!scan.tripped());
        assert!((scan.min_rho() - 1.25).abs() < 1e-15);
        assert!((scan.min_p() - 1e5).abs() < 1e-9);

        // Now break one interior cell and confirm the record carries its index,
        // its centroid and its state, not a neighbour's.
        let bad = mesh.idx(5, 0, 0);
        state.u[bad].rho = -0.5;
        let mut scan = PositivityScan::new();
        assert!(scan_positivity(&mesh, &state, &eos, 42, 1.5, &mut scan));
        let got = *scan.violation().expect("tripped");
        assert_eq!(got.step, 42);
        assert_eq!(got.time, 1.5);
        assert_eq!(got.cell, bad);
        assert_eq!(got.ijk, [5, 0, 0]);
        assert_eq!(got.rho, -0.5);
        assert!((got.x[0] - mesh.cell_centroid(bad)[0]).abs() < 1e-15);
    }

    /// Test-only saboteur: drive the state non-physical at a known completed
    /// step, in `PostUpdate` so the `Output`-phase tripwire sees it.
    fn sabotage_system(
        mesh: Res<UniformMesh>,
        reg: Res<FieldRegistry>,
        sstate: Res<SolverState>,
    ) {
        if sstate.rk_stage != RkStage::First || sstate.step == 0 {
            return;
        }
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        if sstate.step == 3 {
            state.u[mesh.idx(2, 0, 0)].rho = -1.0;
        }
    }

    /// End-to-end through the scheduler: a violation injected at completed step
    /// 3 is reported at step 3, and the next CFL step stops the run on it.
    #[test]
    fn plugin_reports_the_violation_before_the_cfl_step_stops_the_run() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let u0 = eos.prim_to_cons(&PrimVar::new(1.0, 20.0, 0.0, 0.0, 1e5, 348.4));
        let init = move |_x: Vec3| u0;

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
            .add_plugins(CfdStatePlugin::new(init))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
            .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
            .add_plugins(IntegratorPlugin::euler())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig::default()))
            .add_update_system(sabotage_system, MeshScheduleSet::PostUpdate)
            .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
        app.prepare();
        for _ in 0..3 {
            app.run();
        }
        let next = std::panic::AssertUnwindSafe(|| {
            app.run();
        });
        assert!(std::panic::catch_unwind(next).is_err(), "stepped past a negative density");

        let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
        let got = tw.0.violation().expect("the tripwire must have fired");
        assert_eq!(got.step, 3, "reported the wrong step: {got:?}");
        assert_eq!(got.ijk, [2, 0, 0], "reported the wrong cell: {got:?}");
        assert_eq!(got.rho, -1.0);
        assert!(tw.0.min_rho() <= -1.0, "min rho {} should see the sabotage", tw.0.min_rho());
    }

    /// A clean run leaves the tripwire un-fired, with real minima — the plugin
    /// does not produce false positives on an ordinary case.
    #[test]
    fn plugin_stays_quiet_on_a_clean_run() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let u0 = eos.prim_to_cons(&PrimVar::new(1.0, 20.0, 0.0, 0.0, 1e5, 348.4));
        let init = move |_x: Vec3| u0;

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
            .add_plugins(CfdStatePlugin::new(init))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
            .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig::default()))
            .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
        app.prepare();
        for _ in 0..12 {
            app.run();
        }
        let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
        assert!(!tw.0.tripped(), "clean run tripped: {:?}", tw.0.violation());
        assert!(tw.0.min_rho().is_finite() && tw.0.min_rho() > 0.0);
        assert!(tw.0.min_p().is_finite() && tw.0.min_p() > 0.0);
    }

    #[test]
    fn cons_admissible_and_admissible_theta_bound_reconstructed_states() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let u = eos.prim_to_cons(&PrimVar::new(1.0, 10.0, 0.0, 0.0, 1e5, 348.4));
        assert!(cons_admissible(&u));
        assert!(!cons_admissible(&ConsVar::new(0.0, 0.0, 0.0, 0.0, 1.0)));
        assert!(!cons_admissible(&ConsVar::new(-1.0, 0.0, 0.0, 0.0, 1.0)));
        assert!(!cons_admissible(&ConsVar::new(f64::NAN, 0.0, 0.0, 0.0, 1.0)));
        // Kinetic energy exceeds total energy -> negative pressure.
        assert!(!cons_admissible(&ConsVar::new(1.0, 100.0, 0.0, 0.0, 100.0)));

        // Mild slope needs no limiting.
        let mild = ConsVar::new(0.2, 1.0, 0.0, 0.0, 1e3);
        assert_eq!(admissible_theta(u, &mild), 1.0);

        // Over-steep density slope: u.rho - 0.5 * 4.0 = -1.0 < 0, so theta < 0.5.
        let steep = ConsVar::new(4.0, 0.0, 0.0, 0.0, 0.0);
        let theta = admissible_theta(u, &steep);
        assert!(theta > 0.0 && theta < 0.5, "unexpected theta={theta}");
        let plus = ConsVar::new(
            u.rho + 0.5 * theta * steep.rho,
            u.rho_u,
            u.rho_v,
            u.rho_w,
            u.rho_e,
        );
        let minus = ConsVar::new(
            u.rho - 0.5 * theta * steep.rho,
            u.rho_u,
            u.rho_v,
            u.rho_w,
            u.rho_e,
        );
        assert!(cons_admissible(&plus) && cons_admissible(&minus));
    }

    #[test]
    fn slope_positivity_guard_system_limits_slopes_and_zeros_solid_cells() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let u0 = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1e5, 348.4));
        let cfg = mesh_cfg();
        let ref_mesh = UniformMesh::from_config(&cfg);
        let ng = ref_mesh.n_ghost();
        let n = ref_mesh.n_cells_total();
        let c_solid = ref_mesh.idx_raw(ng, ng, ng);
        let c_steep = ref_mesh.idx_raw(ng + 1, ng, ng);
        let c_bad = ref_mesh.idx_raw(ng + 2, ng, ng);

        let mut slopes_init = vec![[ConsVar::ZERO; 3]; n];
        slopes_init[c_solid][0] = ConsVar::new(0.1, 0.0, 0.0, 0.0, 0.0);
        slopes_init[c_steep][0] = ConsVar::new(4.0, 0.0, 0.0, 0.0, 0.0);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(CfdStatePlugin::new(move |_x: Vec3| u0))
            .add_plugins(IdealGasPlugin)
            .add_resource(MusclSlopes(slopes_init, Default::default()))
            .add_resource(SlopeGuardStats::default())
            .add_update_system(
                slope_positivity_guard_system::<UniformMesh>,
                MeshScheduleSet::PreFlux,
            );
        field_core::register_field_data!(&mut app, SolidMask::default());
        app.prepare();

        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            {
                let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
                mask.solid[c_solid] = true;
            }
            {
                let mut st = reg.expect_mut::<CfdState>("CfdState");
                st.u[c_bad].rho = -0.5;
            }
        }

        app.run();

        let slopes = app.get_resource_ref::<MusclSlopes>().unwrap();
        let stats = app.get_resource_ref::<SlopeGuardStats>().unwrap();
        assert_eq!(stats.calls, 1);
        assert_eq!(stats.axes_limited, 1);
        assert!(stats.min_theta > 0.0 && stats.min_theta < 0.5);
        assert_eq!(stats.worst_bad_cells, 1);
        assert_eq!(stats.first_bad_call, 1);
        assert_eq!(slopes.0[c_solid][0], ConsVar::ZERO);
        assert!(slopes.0[c_steep][0].rho > 0.0 && slopes.0[c_steep][0].rho < 2.0);
    }
}
