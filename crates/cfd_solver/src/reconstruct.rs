//! Selectable MUSCL **reconstruction variables**, and the positivity-preserving
//! slope clip wired onto them.
//!
//! # Why this module exists
//!
//! `bench_prandtl_meyer` measured, and withheld, a hard robustness defect: HLLC
//! with MUSCL(monotonized-central) + TVD-RK3 drives a face state out of the
//! physical range on a centred expansion at `M₁ = 5` turned through `20°`
//! (`p` falls 24×, `ρ` 9.7×, over 24.6° of turn) after 462 RK3 steps. Halving
//! the Courant number does **not** cure it — it dies 3.3× later in step count —
//! and minmod does. The cause is therefore in the reconstruction, not the time
//! step.
//!
//! The reconstruction in [`crate::compute_slopes_system`] limits the **conserved**
//! variables componentwise. That is the usual robust heuristic, and it has a
//! specific failure mode which is exactly the one measured: nothing in it
//! constrains the *pressure* of the extrapolated state. `p` is recovered as
//!
//! ```text
//! p = (γ-1) · (ρe − ½|m|²/ρ)
//! ```
//!
//! a difference of two independently-limited quantities divided by a third. Each
//! of `ρ`, `m`, `ρe` can be extrapolated to a perfectly positive value while the
//! *combination* has `ρe < ½|m|²/ρ`, i.e. negative internal energy. In a strong
//! expansion that is not a remote possibility: the thermal part of `ρe` is a
//! small and shrinking fraction of the kinetic part (at `M = 8.3`,
//! `½|m|²/ρ / ρe = γ(γ-1)M²/2 / (1 + γ(γ-1)M²/2) = 0.951`), so the face state has
//! only 4.9 % of its total energy left to lose before `p ≤ 0`, while the slopes
//! of `ρe` and of `m` are each of order the full cell-to-cell variation.
//!
//! Three selectable answers are offered here, all **off by default**:
//!
//! * [`ReconstructVars::Primitive`] — limit and extrapolate `(ρ, u, v, w, p, T)`
//!   instead. Pressure is then reconstructed *directly* and linearly, so it can
//!   only go negative if the limited slope exceeds twice the cell pressure; the
//!   `ρe < ½|m|²/ρ` cancellation above cannot occur at all.
//! * [`ReconstructVars::Characteristic`] — project the one-sided primitive
//!   differences onto the local acoustic/entropy/shear eigenvectors, limit those
//!   amplitudes, and project back. This stops one wave's slope from being clipped
//!   by another's, which is the classic cure for the over/undershoot a
//!   componentwise limiter produces where several waves overlap.
//! * [`PositivityClip`] — a scalar slope scale `θ ∈ [0, 1]`, per cell, chosen so
//!   that *every* face state this cell reconstructs keeps a stated fraction of
//!   the cell's own `ρ` and `p`. This is a **guarantee**, not a heuristic, and it
//!   composes with any of the three variable sets.
//!
//! # What is default, and why nothing moves
//!
//! [`ReconstructionConfig::default`] is `Conserved` + clip off, and when that is
//! what is selected [`crate::MusclPlugin`] registers the **pre-existing**
//! [`crate::compute_slopes_system`] / [`crate::muscl_flux_system`] pair, byte for
//! byte the code that produced every committed number in this repo. The
//! generalised systems in this module are registered only when a non-default
//! option is asked for. The test `conserved_mode_reproduces_the_legacy_rhs_bitwise`
//! then shows that the generalised path, set to `Conserved` with the clip off,
//! reproduces the legacy RHS **bitwise** — so the two paths are the same scheme
//! and not merely similar ones, and the dispatch above is belt and braces rather
//! than a second scheme hiding behind a default.
//!
//! # Component order
//!
//! A [`Slope`] is six `f64`. In [`ReconstructVars::Conserved`] they are
//! `(ρ, ρu, ρv, ρw, ρe, unused)`; in the other two they are `(ρ, u, v, w, p, T)`.
//! The sixth slot carries temperature so that a primitive face state round-trips
//! through an EOS that reads `PrimVar::t` (`IdealGas::prim_to_cons` does not, but
//! the trait permits it).

use std::marker::PhantomData;

use cfd_eos::{Eos, EosResource};
use cfd_riemann::RiemannFlux;
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{CartesianMesh, FieldRegistry, MeshScheduleSet, Vec3};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::positivity::{backtracking_slope_scale, face_state_is_positive, PositivityClip};
use crate::{limited_slope_fn, RiemannFluxResource, SlopeLimiter};

/// Which variables the MUSCL slopes are built and limited in.
///
/// All three are the *same* half-cell linear reconstruction with the *same*
/// [`SlopeLimiter`]; they differ only in the basis the limiter acts in, which is
/// what decides whether the extrapolated state can leave the physical range.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub enum ReconstructVars {
    /// `(ρ, ρu, ρv, ρw, ρe)`, limited componentwise. **Today's scheme**, and the
    /// default, so that no committed number in this repo moves.
    #[default]
    Conserved,
    /// `(ρ, u, v, w, p, T)`, limited componentwise. Pressure and density are
    /// reconstructed directly, which removes the negative-internal-energy
    /// cancellation described in the module docs.
    Primitive,
    /// Primitive differences projected onto the local characteristic fields
    /// (`p ∓ ρc·uₙ` acoustic, `ρ − p/c²` entropy, the two transverse velocities
    /// as shear, `T` as a passive scalar), limited there, and projected back.
    Characteristic,
}

impl ReconstructVars {
    /// Parse the spelling used by the benchmarks' `--reconstruct` flags.
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "conserved" | "cons" => Some(Self::Conserved),
            "primitive" | "prim" => Some(Self::Primitive),
            "characteristic" | "char" => Some(Self::Characteristic),
            _ => None,
        }
    }

    /// The short name used in result files and plot labels.
    pub fn name(self) -> &'static str {
        match self {
            Self::Conserved => "conserved",
            Self::Primitive => "primitive",
            Self::Characteristic => "characteristic",
        }
    }
}

/// The full reconstruction selection: which variables, and whether the
/// positivity clip is applied on top.
#[derive(Clone, Copy, Debug, PartialEq, Default, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct ReconstructionConfig {
    pub vars: ReconstructVars,
    pub clip: PositivityClip,
}

impl ReconstructionConfig {
    /// Is this exactly the historical scheme — conserved variables, no clip?
    ///
    /// [`crate::MusclPlugin`] uses this to decide whether to register the legacy
    /// systems or the generalised ones, so that the default path is not merely
    /// numerically equal to the old one but *is* the old one.
    pub fn is_legacy(&self) -> bool {
        self.vars == ReconstructVars::Conserved && !self.clip.enabled
    }

    /// A label naming both halves, for result files.
    pub fn label(&self) -> String {
        if self.clip.enabled {
            format!("{}+clip{}", self.vars.name(), self.clip.p_frac)
        } else {
            self.vars.name().to_string()
        }
    }

    /// Diagnostic environment override, so that a validated benchmark can be
    /// **re-run** under a different reconstruction *without editing it*.
    ///
    /// This exists for one narrow purpose: `bench_prandtl_meyer`,
    /// `bench_riemann_suite` and `bench_carbuncle` are owned by other work and
    /// must not be touched, yet the question "would this option move their
    /// verdicts" has to be answered with their own code. Unset — which is how
    /// every committed run script, every CI invocation and every result file in
    /// this repo leaves it — this is the identity function, so the default path
    /// is untouched. Set, it prints a banner to stderr, so a log from an
    /// overridden run identifies itself and can never be mistaken for a
    /// committed baseline.
    ///
    /// * `CFD_RECONSTRUCTION` = `conserved` | `primitive` | `characteristic`
    /// * `CFD_POSITIVITY_CLIP` = `off` | `on` | a floor fraction, e.g. `0.05`
    pub fn with_env_override(mut self) -> Self {
        let mut touched = false;
        if let Ok(v) = std::env::var("CFD_RECONSTRUCTION") {
            let v = v.trim().to_ascii_lowercase();
            if !v.is_empty() {
                self.vars = ReconstructVars::parse(&v)
                    .unwrap_or_else(|| panic!("CFD_RECONSTRUCTION={v:?} is not conserved|primitive|characteristic"));
                touched = true;
            }
        }
        if let Ok(v) = std::env::var("CFD_POSITIVITY_CLIP") {
            let v = v.trim().to_ascii_lowercase();
            if !v.is_empty() {
                self.clip = match v.as_str() {
                    "off" | "0" | "false" => PositivityClip::default(),
                    "on" | "1" | "true" => PositivityClip::on(),
                    other => {
                        let f: f64 = other.parse().unwrap_or_else(|e| {
                            panic!("CFD_POSITIVITY_CLIP={other:?}: expected off|on|<fraction> ({e})")
                        });
                        assert!(f > 0.0 && f < 1.0, "CFD_POSITIVITY_CLIP fraction {f} must be in (0,1)");
                        PositivityClip::with_floors(f, f)
                    }
                };
                touched = true;
            }
        }
        if touched {
            eprintln!(
                "### CFD_RECONSTRUCTION OVERRIDE ACTIVE: vars={} clip={} \
                 (rho_frac={} p_frac={}) -- this run is NOT a committed baseline",
                self.vars.name(),
                self.clip.enabled,
                self.clip.rho_frac,
                self.clip.p_frac
            );
        }
        self
    }
}

/// Six limited slope components, in the basis the active [`ReconstructVars`]
/// names. See the module docs for the component order.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Slope(pub [f64; 6]);

impl Slope {
    pub const ZERO: Slope = Slope([0.0; 6]);
}

#[inline]
fn pack_cons(u: &ConsVar) -> [f64; 6] {
    [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e, 0.0]
}

#[inline]
fn pack_prim(w: &PrimVar) -> [f64; 6] {
    [w.rho, w.u, w.v, w.w, w.p, w.t]
}

#[inline]
fn unpack_prim(a: [f64; 6]) -> PrimVar {
    PrimVar::new(a[0], a[1], a[2], a[3], a[4], a[5])
}

/// Per-cell reconstruction scratch: the limited slopes, the cached primitive
/// state (computed once per substep rather than once per face), and the clip
/// scale actually applied, which the benchmark reports.
#[derive(Default)]
pub struct ReconScratch {
    /// Limited slopes, one [`Slope`] per axis, indexed by **full** cell index.
    pub slope: Vec<[Slope; 3]>,
    /// Cell primitive state, indexed by full cell index. Filled for every cell
    /// including ghosts, because a face's `other` side may be a ghost.
    pub prim: Vec<PrimVar>,
    /// Clip scale `θ` applied in each cell this substep (`1.0` when the clip is
    /// off or did not bind). Indexed by full cell index.
    pub theta: Vec<f64>,
    /// How many local cells had `θ < 1` in the most recent substep.
    pub clipped_cells: usize,
    /// Smallest `θ` applied in the most recent substep.
    pub min_theta: f64,
}

/// Mean of the neighbours' packed reconstruction-variable vectors across one
/// axis face. `None` when the neighbour is across a non-local boundary, which
/// drops *that axis only* to first order — the same rule as
/// [`crate::compute_slopes_system`].
#[inline]
fn neighbor_mean_packed(
    idx: &[usize],
    vars: ReconstructVars,
    u: &[ConsVar],
    prim: &[PrimVar],
) -> Option<[f64; 6]> {
    if idx.is_empty() {
        return None;
    }
    let mut s = [0.0f64; 6];
    for &i in idx {
        let v = match vars {
            ReconstructVars::Conserved => pack_cons(&u[i]),
            _ => pack_prim(&prim[i]),
        };
        for (a, b) in s.iter_mut().zip(v.iter()) {
            *a += *b;
        }
    }
    let inv = 1.0 / idx.len() as f64;
    for a in s.iter_mut() {
        *a *= inv;
    }
    Some(s)
}

/// Limit the forward/backward differences of a characteristic projection of the
/// primitive differences, and project the result back to primitive slopes.
///
/// For axis `a`, with `n = a` the normal velocity component and `t1`, `t2` the
/// two transverse ones, the six fields limited are
///
/// ```text
/// α₋ = dp − ρc·duₙ     (the u−c acoustic amplitude)
/// αₛ = dρ − dp/c²      (the entropy amplitude)
/// α₊ = dp + ρc·duₙ     (the u+c acoustic amplitude)
/// du_t1, du_t2         (the two shear amplitudes, already characteristic)
/// dT                   (passive; not a wave of the Euler system)
/// ```
///
/// and the inverse is `dp = ½(α₊+α₋)`, `duₙ = (α₊−α₋)/(2ρc)`, `dρ = αₛ + dp/c²`.
/// At `ρc = 0` the projection is singular and the axis falls back to
/// componentwise primitive limiting, which is what the cell deserves: a vacuum
/// cell has no acoustic basis.
#[inline]
fn characteristic_slope(
    fwd: [f64; 6],
    bwd: [f64; 6],
    axis: usize,
    rho: f64,
    c: f64,
    lim: fn(f64, f64) -> f64,
) -> [f64; 6] {
    let n = 1 + axis;
    let (t1, t2) = match axis {
        0 => (2usize, 3usize),
        1 => (1usize, 3usize),
        _ => (1usize, 2usize),
    };
    let rc = rho * c;
    if !(rc > 0.0) || !(c > 0.0) {
        let mut o = [0.0f64; 6];
        for k in 0..6 {
            o[k] = lim(fwd[k], bwd[k]);
        }
        return o;
    }
    let proj = |d: [f64; 6]| -> [f64; 3] {
        // (α₋, αₛ, α₊)
        [d[4] - rc * d[n], d[0] - d[4] / (c * c), d[4] + rc * d[n]]
    };
    let (pf, pb) = (proj(fwd), proj(bwd));
    let am = lim(pf[0], pb[0]);
    let as_ = lim(pf[1], pb[1]);
    let ap = lim(pf[2], pb[2]);

    let dp = 0.5 * (ap + am);
    let dun = (ap - am) / (2.0 * rc);
    let drho = as_ + dp / (c * c);

    let mut o = [0.0f64; 6];
    o[0] = drho;
    o[n] = dun;
    o[t1] = lim(fwd[t1], bwd[t1]);
    o[t2] = lim(fwd[t2], bwd[t2]);
    o[4] = dp;
    o[5] = lim(fwd[5], bwd[5]);
    o
}

/// Reconstruct a cell's conserved state at `face_centroid` from its slopes, in
/// whichever variables they are held, scaled by `theta`.
///
/// The geometry-signed half-cell extrapolation is identical to
/// [`crate::reconstruct_to_face`]; only the basis differs. For
/// [`ReconstructVars::Conserved`] the arithmetic is the same operation in the
/// same order, which is what makes the bitwise-equality test possible.
pub fn reconstruct_face_state(
    vars: ReconstructVars,
    eos: &dyn Eos,
    u_self: &ConsVar,
    w_self: &PrimVar,
    slope: &[Slope; 3],
    theta: f64,
    face_centroid: Vec3,
    cc: Vec3,
) -> ConsVar {
    let frac = |axis: usize| -> f64 {
        if face_centroid[axis] > cc[axis] {
            0.5
        } else if face_centroid[axis] < cc[axis] {
            -0.5
        } else {
            0.0
        }
    };
    match vars {
        ReconstructVars::Conserved => {
            let mut u = *u_self;
            for axis in 0..3 {
                let s = slope[axis].0;
                let f = frac(axis) * theta;
                u += ConsVar::new(s[0], s[1], s[2], s[3], s[4]) * f;
            }
            u
        }
        _ => {
            let mut a = pack_prim(w_self);
            for axis in 0..3 {
                let s = slope[axis].0;
                let f = frac(axis) * theta;
                for k in 0..6 {
                    a[k] += s[k] * f;
                }
            }
            eos.prim_to_cons(&unpack_prim(a))
        }
    }
}

/// The candidate face states a cell reconstructs: `±½Δ` on each of the three
/// axes. On a Cartesian mesh every axis-aligned face is one of these six (a
/// 1-cell-thick direction contributes a zero slope and so repeats the cell
/// state), which is why a single scalar `θ` per cell is enough to bound them all.
#[inline]
fn clip_scale_for_cell(
    vars: ReconstructVars,
    eos: &dyn Eos,
    clip: &PositivityClip,
    u_self: &ConsVar,
    w_self: &PrimVar,
    slope: &[Slope; 3],
) -> f64 {
    let rho_floor = clip.rho_frac * u_self.rho;
    let p_floor = clip.p_frac * eos.pressure(u_self);
    // A cell that is already non-physical has no safe slope: drop it to first
    // order and let the tripwire report the cell, rather than scaling a slope
    // against a negative floor (which every θ would "satisfy").
    if !(rho_floor > 0.0) || !(p_floor > 0.0) {
        return 0.0;
    }
    let cc = [0.0f64; 3];
    let acceptable = |theta: f64| -> bool {
        for axis in 0..3 {
            for sgn in [1.0f64, -1.0] {
                let mut fc = [0.0f64; 3];
                fc[axis] = sgn;
                let u_face = reconstruct_face_state(
                    vars,
                    eos,
                    u_self,
                    w_self,
                    slope,
                    theta,
                    fc,
                    cc,
                );
                if !face_state_is_positive(&u_face, eos, rho_floor, p_floor) {
                    return false;
                }
            }
        }
        true
    };
    backtracking_slope_scale(acceptable, clip.max_halvings)
}

/// Per-axis neighbour means in packed reconstruction variables: `[axis][0]` is
/// the minus side, `[axis][1]` the plus side. `None` drops *that axis only* to
/// first order.
pub type PackedNeighbors = [[Option<[f64; 6]>; 2]; 3];

/// The per-cell slope core, shared by the scheduler pass and by the stencil
/// replay API below, so that a unit test and a running solver cannot disagree
/// about what the reconstruction does.
fn slopes_from_packed(
    cfg: ReconstructionConfig,
    lim: fn(f64, f64) -> f64,
    self_packed: [f64; 6],
    rho_self: f64,
    csound: f64,
    nbr: &PackedNeighbors,
) -> [Slope; 3] {
    let mut s = [Slope::ZERO; 3];
    for axis in 0..3 {
        let (Some(un), Some(up)) = (nbr[axis][0], nbr[axis][1]) else { continue };
        let mut fwd = [0.0f64; 6];
        let mut bwd = [0.0f64; 6];
        for k in 0..6 {
            fwd[k] = up[k] - self_packed[k];
            bwd[k] = self_packed[k] - un[k];
        }
        s[axis] = Slope(match cfg.vars {
            ReconstructVars::Characteristic => {
                characteristic_slope(fwd, bwd, axis, rho_self, csound, lim)
            }
            _ => {
                let mut o = [0.0f64; 6];
                for k in 0..6 {
                    o[k] = lim(fwd[k], bwd[k]);
                }
                o
            }
        });
    }
    s
}

/// One cell plus its axis-neighbour means — **everything** the reconstruction
/// reads about a cell.
///
/// This exists so that a state recorded from a failing run can be replayed in a
/// unit test with no mesh, no scheduler and no time integrator: the question
/// "does this option keep the face state physical on the measured failing state"
/// is then answered by arithmetic on committed numbers, and the answer cannot
/// drift with the harness around it.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stencil {
    pub u: ConsVar,
    /// Minus-side neighbour mean per axis; `None` = no neighbour on that side.
    pub minus: [Option<ConsVar>; 3],
    /// Plus-side neighbour mean per axis.
    pub plus: [Option<ConsVar>; 3],
}

impl Stencil {
    /// Convenience for a 1-D-in-`x` stencil, the shape a recorded failure is
    /// usually reduced to.
    pub fn x_only(minus: ConsVar, u: ConsVar, plus: ConsVar) -> Self {
        Self { u, minus: [Some(minus), None, None], plus: [Some(plus), None, None] }
    }
}

/// The limited slopes, and the clip scale, this option would give on `st`.
pub fn slopes_from_stencil(
    cfg: ReconstructionConfig,
    limiter: SlopeLimiter,
    eos: &dyn Eos,
    st: &Stencil,
) -> ([Slope; 3], f64) {
    let lim = limited_slope_fn(limiter);
    let w_self = eos.cons_to_prim(&st.u);
    let self_packed = match cfg.vars {
        ReconstructVars::Conserved => pack_cons(&st.u),
        _ => pack_prim(&w_self),
    };
    let pack = |o: Option<ConsVar>| -> Option<[f64; 6]> {
        o.map(|u| match cfg.vars {
            ReconstructVars::Conserved => pack_cons(&u),
            _ => pack_prim(&eos.cons_to_prim(&u)),
        })
    };
    let mut nbr: PackedNeighbors = Default::default();
    for axis in 0..3 {
        nbr[axis][0] = pack(st.minus[axis]);
        nbr[axis][1] = pack(st.plus[axis]);
    }
    let csound =
        if cfg.vars == ReconstructVars::Characteristic { eos.sound_speed(&st.u) } else { 0.0 };
    let s = slopes_from_packed(cfg, lim, self_packed, w_self.rho, csound, &nbr);
    let theta = if cfg.clip.enabled {
        clip_scale_for_cell(cfg.vars, eos, &cfg.clip, &st.u, &w_self, &s)
    } else {
        1.0
    };
    (s, theta)
}

/// Every face state this option reconstructs from `st`: `[axis][0]` is the
/// minus-side face (`−½Δ`), `[axis][1]` the plus side.
///
/// All six are returned whether or not the axis has neighbours, because a face
/// on an axis with no slope reconstructs to the cell-centre state, which is
/// exactly what the running solver does there.
pub fn face_states_from_stencil(
    cfg: ReconstructionConfig,
    limiter: SlopeLimiter,
    eos: &dyn Eos,
    st: &Stencil,
) -> [[ConsVar; 2]; 3] {
    let (s, theta) = slopes_from_stencil(cfg, limiter, eos, st);
    let w_self = eos.cons_to_prim(&st.u);
    let cc = [0.0f64; 3];
    let mut out = [[ConsVar::ZERO; 2]; 3];
    for axis in 0..3 {
        for (k, sgn) in [(0usize, -1.0f64), (1usize, 1.0)] {
            let mut fc = [0.0f64; 3];
            fc[axis] = sgn;
            out[axis][k] =
                reconstruct_face_state(cfg.vars, eos, &st.u, &w_self, &s, theta, fc, cc);
        }
    }
    out
}

/// A reconstruction that produced a non-physical **face** state, recorded
/// verbatim together with the stencil that produced it.
///
/// This is the diagnostic the withheld `bench_prandtl_meyer` point could not
/// give: its harness checks cell `ρ` after a completed step, by which time the
/// bad face state is three RK stages in the past and the stencil that made it is
/// gone. Scanning the *reconstruction* instead catches the event itself.
#[derive(Debug, Clone, Copy)]
pub struct FaceViolation {
    pub step: u64,
    pub time: f64,
    pub cell: usize,
    pub x: [f64; 3],
    /// Which face of the cell: axis, and `+1`/`-1` for the plus/minus side.
    pub axis: usize,
    pub side: i32,
    pub rho_face: f64,
    pub p_face: f64,
    pub stencil: Stencil,
}

/// Scan every local cell's reconstructed face states and return the **first**
/// non-physical one, in `i`-fastest order.
///
/// Costs one extra reconstruction pass, so a benchmark calls it on completed
/// steps only and says so where a reviewer can see it.
pub fn scan_face_positivity<M: CartesianMesh>(
    mesh: &M,
    state: &CfdState,
    eos: &dyn Eos,
    limiter: SlopeLimiter,
    cfg: ReconstructionConfig,
    step: u64,
    time: f64,
) -> Option<FaceViolation> {
    let n = mesh.n_cells_total();
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let mean = |idx: &[usize]| -> Option<ConsVar> {
            if idx.is_empty() {
                return None;
            }
            let mut s = ConsVar::ZERO;
            for &i in idx {
                s += state.u[i];
            }
            Some(s * (1.0 / idx.len() as f64))
        };
        let mut st = Stencil { u: state.u[c], minus: [None; 3], plus: [None; 3] };
        for axis in 0..3 {
            st.minus[axis] = mean(mesh.axis_neighbors(c, axis, false));
            st.plus[axis] = mean(mesh.axis_neighbors(c, axis, true));
        }
        let faces = face_states_from_stencil(cfg, limiter, eos, &st);
        for axis in 0..3 {
            for (k, sgn) in [(0usize, -1i32), (1usize, 1)] {
                let uf = faces[axis][k];
                let pf = eos.pressure(&uf);
                if !(uf.rho > 0.0) || !(pf > 0.0) {
                    return Some(FaceViolation {
                        step,
                        time,
                        cell: c,
                        x: mesh.cell_centroid(c),
                        axis,
                        side: sgn,
                        rho_face: uf.rho,
                        p_face: pf,
                        stencil: st,
                    });
                }
            }
        }
    }
    None
}

/// `PreFlux`: the generalised slope pass. Fills [`ReconScratch`] with the cached
/// primitives, the limited slopes in the configured basis, and the per-cell clip
/// scale.
pub fn compute_recon_slopes_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    limiter: Res<SlopeLimiter>,
    cfg: Res<ReconstructionConfig>,
    mut sc: ResMut<ReconScratch>,
) {
    let cfg = *cfg;
    let lim = limited_slope_fn(*limiter);
    let eos: &dyn Eos = &*eos.0;
    let state = reg.expect::<CfdState>("CfdState not registered");

    let n = mesh.n_cells_total();
    sc.slope.resize(n, [Slope::ZERO; 3]);
    sc.prim.resize(n, PrimVar::default());
    sc.theta.resize(n, 1.0);

    // Primitives for every cell, ghosts included: a face's `other` side can be a
    // BC-filled ghost whose cell-centre primitive state the flux pass needs.
    if cfg.vars != ReconstructVars::Conserved {
        for c in 0..n {
            sc.prim[c] = eos.cons_to_prim(&state.u[c]);
        }
    }

    let mut clipped = 0usize;
    let mut min_theta = 1.0f64;
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            sc.slope[c] = [Slope::ZERO; 3];
            sc.theta[c] = 1.0;
            continue;
        }
        let u_self = state.u[c];
        let w_self = sc.prim[c];
        let self_packed = match cfg.vars {
            ReconstructVars::Conserved => pack_cons(&u_self),
            _ => pack_prim(&w_self),
        };
        let csound = if cfg.vars == ReconstructVars::Characteristic {
            eos.sound_speed(&u_self)
        } else {
            0.0
        };

        let mut nbr: PackedNeighbors = Default::default();
        for axis in 0..3 {
            nbr[axis][0] = neighbor_mean_packed(
                mesh.axis_neighbors(c, axis, false),
                cfg.vars,
                &state.u,
                &sc.prim,
            );
            nbr[axis][1] = neighbor_mean_packed(
                mesh.axis_neighbors(c, axis, true),
                cfg.vars,
                &state.u,
                &sc.prim,
            );
        }
        let s = slopes_from_packed(cfg, lim, self_packed, w_self.rho, csound, &nbr);

        let theta = if cfg.clip.enabled {
            clip_scale_for_cell(cfg.vars, eos, &cfg.clip, &u_self, &w_self, &s)
        } else {
            1.0
        };
        if theta < 1.0 {
            clipped += 1;
            min_theta = min_theta.min(theta);
        }
        sc.slope[c] = s;
        sc.theta[c] = theta;
    }
    sc.clipped_cells = clipped;
    sc.min_theta = min_theta;
}

/// `Flux`: the generalised MUSCL sweep. Same conservative two-sided scatter and
/// the same boundary-face rule as [`crate::muscl_flux_system`] — physical-boundary
/// faces stay first order so the wall ghost reflection keeps the zero mass flux —
/// with the face states taken from [`ReconScratch`].
pub fn recon_flux_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    cfg: Res<ReconstructionConfig>,
    sc: Res<ReconScratch>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let vars = cfg.vars;

    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];

        let interior = f.patch.is_none();
        let u_l = if interior {
            reconstruct_face_state(
                vars,
                eos,
                &state.u[f.owner],
                &sc.prim[f.owner],
                &sc.slope[f.owner],
                sc.theta[f.owner],
                f.centroid,
                mesh.cell_centroid(f.owner),
            )
        } else {
            state.u[f.owner]
        };
        let u_r = if interior && mesh.is_local_cell(f.other) {
            reconstruct_face_state(
                vars,
                eos,
                &state.u[f.other],
                &sc.prim[f.other],
                &sc.slope[f.other],
                sc.theta[f.other],
                f.centroid,
                mesh.cell_centroid(f.other),
            )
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

/// The generalised-reconstruction half of [`crate::MusclPlugin`], registered by
/// it when a non-default [`ReconstructionConfig`] is selected. Not meant to be
/// added directly; use `MusclPlugin::with_reconstruction`.
pub(crate) struct ReconPlugin<M: CartesianMesh> {
    pub(crate) cfg: ReconstructionConfig,
    pub(crate) _marker: PhantomData<fn() -> M>,
}

impl<M: CartesianMesh> Plugin for ReconPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.cfg);
        app.add_resource(ReconScratch { min_theta: 1.0, ..Default::default() });
        app.add_update_system(compute_recon_slopes_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(recon_flux_system::<M>, MeshScheduleSet::Flux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["reconstruction"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["cfd_state", "eos", "mesh"]
    }
}
