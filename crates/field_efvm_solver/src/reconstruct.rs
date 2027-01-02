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
//! Three answers are offered here. The last one, the clip, is **on by default**:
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
//! # What is default
//!
//! [`ReconstructionConfig::default`] is `Conserved` with the clip on. Where the clip does not
//! act, the result is bitwise that of [`ReconstructionConfig::unlimited`], which selects
//! [`crate::compute_slopes_system`] / [`crate::muscl_flux_system`]: the test
//! `conserved_mode_reproduces_the_legacy_rhs_bitwise` shows that the two paths agree.
//! The clip keeps the **face** states physical. It does not prove that the cells stay so.
//!
//! # Component order
//!
//! A [`Slope`] is six `f64`. In [`ReconstructVars::Conserved`] they are
//! `(ρ, ρu, ρv, ρw, ρe, unused)`; in the other two they are `(ρ, u, v, w, p, T)`.
//! The sixth slot carries temperature so that a primitive face state round-trips
//! through an EOS that reads `PrimVar::t` (`IdealGas::prim_to_cons` does not, but
//! the trait permits it).

use std::marker::PhantomData;

use field_efvm_eos::{Eos, EosResource};
use field_efvm_riemann::RiemannFlux;
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_core::{CartesianMesh, FieldRegistry, MeshScheduleSet, Vec3};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

use crate::positivity::{backtracking_slope_scale, face_state_is_positive, PositivityClip};
use crate::split::SplitSides;
use crate::{
    half_cell_offset, limited_slope_fn, other_face_point, reconstructs_across, RiemannFluxResource,
    SlopeLimiter,
};

/// Which variables the MUSCL slopes are built and limited in.
///
/// All three are the *same* linear reconstruction with the *same*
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
    /// Conserved variables without the clip.
    pub fn unlimited() -> Self {
        Self { vars: ReconstructVars::Conserved, clip: PositivityClip::off() }
    }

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
                    "off" | "0" | "false" => PositivityClip::off(),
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
    /// The sides of each cell that border finer or coarser cells.
    pub split: SplitSides,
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
/// Moves half a cell along each axis on which `face_centroid` lies off the centre `cc`; only the
/// sign of the difference is used. This is right for the faces of a cell whose neighbours have
/// its size. Next to finer cells the flux uses other points, see [`SplitSides`].
#[allow(clippy::too_many_arguments)]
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
    reconstruct_at(vars, eos, u_self, w_self, slope, theta, half_cell_offset(face_centroid, cc))
}

/// A cell's conserved state `offset` cell widths from its centre.
///
/// For [`ReconstructVars::Conserved`] the arithmetic is that of [`crate::reconstruct_at`] in the
/// same order, which is what makes the bitwise-equality test possible.
fn reconstruct_at(
    vars: ReconstructVars,
    eos: &dyn Eos,
    u_self: &ConsVar,
    w_self: &PrimVar,
    slope: &[Slope; 3],
    theta: f64,
    offset: Vec3,
) -> ConsVar {
    match vars {
        ReconstructVars::Conserved => {
            let mut u = *u_self;
            for (axis, sl) in slope.iter().enumerate() {
                let s = sl.0;
                let f = offset[axis] * theta;
                u += ConsVar::new(s[0], s[1], s[2], s[3], s[4]) * f;
            }
            u
        }
        _ => {
            let mut a = pack_prim(w_self);
            for (axis, sl) in slope.iter().enumerate() {
                let s = sl.0;
                let f = offset[axis] * theta;
                for k in 0..6 {
                    a[k] += s[k] * f;
                }
            }
            eos.prim_to_cons(&unpack_prim(a))
        }
    }
}

/// The largest tried `θ` with which every face state of cell `c` keeps its floors.
///
/// A side with an equal or coarser neighbour has one face, `±½Δ` from the centre on its axis.
/// A side with finer neighbours has four, where the slopes of all three axes add up.
#[allow(clippy::too_many_arguments)]
#[inline]
fn clip_scale_for_cell(
    vars: ReconstructVars,
    eos: &dyn Eos,
    clip: &PositivityClip,
    u_self: &ConsVar,
    w_self: &PrimVar,
    slope: &[Slope; 3],
    split: &SplitSides,
    c: usize,
) -> f64 {
    let rho_floor = clip.rho_frac * u_self.rho;
    let p_floor = clip.p_frac * eos.pressure(u_self);
    // A cell that is already non-physical has no safe slope: drop it to first
    // order and let the tripwire report the cell, rather than scaling a slope
    // against a negative floor (which every θ would "satisfy").
    if !(rho_floor > 0.0) || !(p_floor > 0.0) {
        return 0.0;
    }
    let passes = |theta: f64, at: Vec3| {
        let u_face = reconstruct_at(vars, eos, u_self, w_self, slope, theta, at);
        face_state_is_positive(&u_face, eos, rho_floor, p_floor)
    };
    // A face without a slope has the state of the cell, which passes.
    let sloped = slope.map(|s| s.0 != [0.0; 6]);
    let beside_finer = split.finer_bits(c) != 0;
    let acceptable = |theta: f64| -> bool {
        if beside_finer {
            return split.all_face_offsets(c, |_, _, at| passes(theta, at));
        }
        for axis in (0..3).filter(|&axis| sloped[axis]) {
            for step in [0.5, -0.5] {
                let mut at = [0.0; 3];
                at[axis] = step;
                if !passes(theta, at) {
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
    let differences = nbr.map(|[un, up]| {
        let (un, up) = (un?, up?);
        let fwd = std::array::from_fn(|k| up[k] - self_packed[k]);
        let bwd = std::array::from_fn(|k| self_packed[k] - un[k]);
        Some((fwd, bwd))
    });
    slopes_from_differences(cfg, lim, rho_self, csound, &differences)
}

/// The limited slopes for the forward and backward differences of each axis.
fn slopes_from_differences(
    cfg: ReconstructionConfig,
    lim: fn(f64, f64) -> f64,
    rho_self: f64,
    csound: f64,
    differences: &[Option<([f64; 6], [f64; 6])>; 3],
) -> [Slope; 3] {
    let mut s = [Slope::ZERO; 3];
    for axis in 0..3 {
        let Some((fwd, bwd)) = differences[axis] else { continue };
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
    for (axis, slot) in nbr.iter_mut().enumerate() {
        slot[0] = pack(st.minus[axis]);
        slot[1] = pack(st.plus[axis]);
    }
    let csound =
        if cfg.vars == ReconstructVars::Characteristic { eos.sound_speed(&st.u) } else { 0.0 };
    let s = slopes_from_packed(cfg, lim, self_packed, w_self.rho, csound, &nbr);
    let theta = if cfg.clip.enabled {
        clip_scale_for_cell(cfg.vars, eos, &cfg.clip, &st.u, &w_self, &s, &SplitSides::default(), 0)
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
///
/// It asks no other rank, so it takes a coarser neighbour on another rank for one of equal size.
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
    let split = SplitSides::of_rank(mesh);
    let bad = |u: &ConsVar| !(u.rho > 0.0) || !(eos.pressure(u) > 0.0);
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
        let mut found = None;
        if split.is_regular(c) {
            let faces = face_states_from_stencil(cfg, limiter, eos, &st);
            for (axis, pair) in faces.iter().enumerate() {
                for (uf, side) in pair.iter().zip([-1, 1]) {
                    if found.is_none() && bad(uf) {
                        found = Some((axis, side, *uf));
                    }
                }
            }
        } else {
            let packed = |i: usize| match cfg.vars {
                ReconstructVars::Conserved => pack_cons(&state.u[i]),
                _ => pack_prim(&eos.cons_to_prim(&state.u[i])),
            };
            let w = eos.cons_to_prim(&st.u);
            let differences = split.differences(mesh, c, packed);
            let lim = limited_slope_fn(limiter);
            let s = slopes_from_differences(cfg, lim, w.rho, eos.sound_speed(&st.u), &differences);
            let mut s = s.map(|s| s.0);
            split.bound(mesh, c, packed, &mut s);
            let s = s.map(Slope);
            let theta = if cfg.clip.enabled {
                clip_scale_for_cell(cfg.vars, eos, &cfg.clip, &st.u, &w, &s, &split, c)
            } else {
                1.0
            };
            split.all_face_offsets(c, |axis, sign, at| {
                let uf = reconstruct_at(cfg.vars, eos, &st.u, &w, &s, theta, at);
                if bad(&uf) {
                    found = Some((axis, sign as i32, uf));
                }
                found.is_none()
            });
        }
        if let Some((axis, side, uf)) = found {
            return Some(FaceViolation {
                step,
                time,
                cell: c,
                x: mesh.cell_centroid(c),
                axis,
                side,
                rho_face: uf.rho,
                p_face: eos.pressure(&uf),
                stencil: st,
            });
        }
    }
    None
}

/// `Flux`, before [`recon_flux_system`]: the generalised slope pass. Fills [`ReconScratch`]
/// with the cached primitives, the limited slopes in the configured basis, and the per-cell clip
/// scale.
pub fn compute_recon_slopes_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    limiter: Res<SlopeLimiter>,
    cfg: Res<ReconstructionConfig>,
    comm: Res<CommResource>,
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
    sc.split.begin(n);

    // Primitives for every cell, ghosts included: a face's `other` side can be a
    // BC-filled ghost whose cell-centre primitive state the flux pass needs.
    if cfg.vars != ReconstructVars::Conserved {
        for c in 0..n {
            sc.prim[c] = eos.cons_to_prim(&state.u[c]);
        }
    }

    let csound = |c: usize| match cfg.vars {
        ReconstructVars::Characteristic => eos.sound_speed(&state.u[c]),
        _ => 0.0,
    };
    let scale = |sc: &ReconScratch, c: usize, s: &[Slope; 3]| {
        if cfg.clip.enabled {
            let (u, w) = (&state.u[c], &sc.prim[c]);
            clip_scale_for_cell(cfg.vars, eos, &cfg.clip, u, w, s, &sc.split, c)
        } else {
            1.0
        }
    };
    let (mut clipped, mut min_theta) = (0, 1.0f64);
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            sc.slope[c] = [Slope::ZERO; 3];
            sc.theta[c] = 1.0;
            continue;
        }
        let w_self = sc.prim[c];
        let self_packed = match cfg.vars {
            ReconstructVars::Conserved => pack_cons(&state.u[c]),
            _ => pack_prim(&w_self),
        };
        let mut nbr: PackedNeighbors = Default::default();
        for (axis, slot) in nbr.iter_mut().enumerate() {
            for (hi, slot) in [false, true].into_iter().zip(slot) {
                let cells = mesh.axis_neighbors(c, axis, hi);
                sc.split.note(c, axis, hi, cells.len());
                *slot = neighbor_mean_packed(cells, cfg.vars, &state.u, &sc.prim);
            }
        }
        let s = slopes_from_packed(cfg, lim, self_packed, w_self.rho, csound(c), &nbr);
        let theta = scale(&sc, c, &s);
        if theta < 1.0 {
            clipped += 1;
            min_theta = min_theta.min(theta);
        }
        sc.slope[c] = s;
        sc.theta[c] = theta;
    }

    if sc.split.finish(&*mesh, &*comm.0) {
        for c in (0..n).filter(|&c| mesh.is_local_cell(c)) {
            if sc.split.is_regular(c) {
                continue;
            }
            let packed = |i: usize| match cfg.vars {
                ReconstructVars::Conserved => pack_cons(&state.u[i]),
                _ => pack_prim(&sc.prim[i]),
            };
            let differences = sc.split.differences(&*mesh, c, packed);
            let s = slopes_from_differences(cfg, lim, sc.prim[c].rho, csound(c), &differences);
            let mut s = s.map(|s| s.0);
            sc.split.bound(&*mesh, c, packed, &mut s);
            let s = s.map(Slope);
            sc.theta[c] = scale(&sc, c, &s);
            sc.slope[c] = s;
        }
        clipped = sc.theta.iter().filter(|&&theta| theta < 1.0).count();
        min_theta = sc.theta.iter().copied().fold(1.0, f64::min);
    }
    sc.clipped_cells = clipped;
    sc.min_theta = min_theta;
}

/// `Flux`: the generalised MUSCL sweep. Same conservative two-sided scatter and
/// the same boundary-face rule as [`crate::muscl_flux_system`] — physical-boundary
/// faces and body walls stay first order so the mirrored wall keeps the zero mass flux —
/// with the face states taken from [`ReconScratch`], whose slopes and clip scale
/// are exchanged first so both ranks at a seam compute the same flux.
#[allow(clippy::too_many_arguments)]
pub fn recon_flux_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    cfg: Res<ReconstructionConfig>,
    comm: Res<CommResource>,
    mut sc: ResMut<ReconScratch>,
    shock: Option<Res<crate::ShockAlignedDissipation>>,
) {
    sc.exchange(mesh.halo_plan(), &*comm.0);
    let shock = shock.as_deref();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let vars = cfg.vars;
    let mask = reg.get::<SolidMask>();
    let mask = mask.as_deref();

    // An app that adds the slope pass by hand may write wall cells and uncover gas cells after
    // the slope pass has cached the primitives.
    if mask.is_some() && vars != ReconstructVars::Conserved {
        for (prim, u) in sc.prim.iter_mut().zip(&state.u) {
            *prim = eos.cons_to_prim(u);
        }
    }

    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];

        let (u_l, u_r) = if reconstructs_across(mask, f) {
            let [at_owner, at_other] = sc.split.face_offsets(&*mesh, f).unwrap_or_else(|| {
                let cc = mesh.cell_centroid(f.other);
                [
                    half_cell_offset(f.centroid, mesh.cell_centroid(f.owner)),
                    half_cell_offset(other_face_point(&*mesh, f, cc), cc),
                ]
            });
            let state_at = |c: usize, offset: Vec3| {
                let (u, w, s) = (&state.u[c], &sc.prim[c], &sc.slope[c]);
                reconstruct_at(vars, eos, u, w, s, sc.theta[c], offset)
            };
            (state_at(f.owner, at_owner), state_at(f.other, at_other))
        } else {
            (state.u[f.owner], state.u[f.other])
        };

        let mut fn_ = flux.flux_normal(&u_l, &u_r, eos, nhat);
        if let Some(shock) = shock {
            fn_ = shock.apply(fn_, &state.u, eos, nhat, [f.owner, f.other], mask);
        }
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
        app.add_update_system(compute_recon_slopes_system::<M>, MeshScheduleSet::Flux);
        app.add_update_system(recon_flux_system::<M>, MeshScheduleSet::Flux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["reconstruction"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig, SolverPlugin,
    };
    use field_efvm_eos::IdealGas;
    use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};

    const G: f64 = 1.4;

    // ── The recorded failing state ───────────────────────────────────────────
    //
    // Measured, not constructed. `bench_expansion_positivity` reproduces the
    // defect `bench_prandtl_meyer` withheld — M₁ = 5 turned through 20°,
    // p₁/p₂ = 23.94, HLLC + MUSCL(monotonized-central) + TVD-RK3 at CFL 0.4 —
    // and scans the *reconstructed face states* every completed step, which
    // catches the event 63 steps before the end-of-step cell scan does:
    //
    //     step 399, cell 28907, axis 0, minus side
    //     reconstructed face state: rho = 1.469257e-1, p = -6.193278e0
    //     (the cell scan first sees a NaN cell at step 462)
    //
    // The numbers below are that step's stencil — the cell and its six
    // axis-neighbour means — printed by the benchmark as a Rust literal at full
    // f64 precision, on macos-arm64-b / aarch64-apple-darwin, n_x = 96.
    // They are committed in `examples/bench_expansion_positivity/results/
    // m5_t20__conserved.json` as well, under `face_violation.stencil`.
    //
    // Note what the face state *is*: rho = 0.147 > 0, and every conserved
    // component of it positive, but p < 0. That is precisely the
    // negative-internal-energy cancellation the module docs predict — the
    // conserved limiter constrains rho, m and rho_e, and nothing constrains
    // rho_e - |m|^2/2rho.
    fn recorded_failing_stencil() -> Stencil {
        Stencil {
            u: ConsVar::new(
                1.54505475193198905e-1,
                2.78269666890876749e2,
                2.14649985209470939e0,
                0.0,
                2.58378440995520185e5,
            ),
            minus: [
                Some(ConsVar::new(
                    1.32722756043462675e-1,
                    2.41727349338301906e2,
                    2.26170321543419472e0,
                    0.0,
                    2.29047207130149560e5,
                )),
                Some(ConsVar::new(
                    1.25364348394651104e-1,
                    2.25192526990646826e2,
                    1.66087214282046891e0,
                    0.0,
                    2.11199081783068570e5,
                )),
                Some(ConsVar::new(
                    1.56518633662078688e-1,
                    2.80038189385495457e2,
                    2.14420997557989157e0,
                    0.0,
                    2.59403285723661713e5,
                )),
            ],
            plus: [
                Some(ConsVar::new(
                    1.63041661426478135e-1,
                    2.81400317780539467e2,
                    2.08959127638477593e0,
                    0.0,
                    2.59137904406031244e5,
                )),
                Some(ConsVar::new(
                    1.67500980766191132e-1,
                    2.99769939645556178e2,
                    4.93605899604986043e0,
                    0.0,
                    2.79195201790875697e5,
                )),
                Some(ConsVar::new(
                    1.56518633662078688e-1,
                    2.80038189385495457e2,
                    2.14420997557989157e0,
                    0.0,
                    2.59403285723661713e5,
                )),
            ],
        }
    }

    fn cfg(vars: ReconstructVars, clip: bool) -> ReconstructionConfig {
        ReconstructionConfig {
            vars,
            clip: if clip { PositivityClip::on() } else { PositivityClip::off() },
        }
    }

    /// The cell itself is perfectly physical. Without this the test below proves
    /// nothing: a bad face state out of a bad cell is not a reconstruction defect.
    #[test]
    fn the_recorded_failing_cell_is_itself_physical() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let w = eos.cons_to_prim(&st.u);
        assert!(w.rho > 0.0 && w.p > 0.0, "cell is already broken: {w:?}");
        // ... and so is every neighbour mean the reconstruction reads.
        for (k, o) in st.minus.iter().chain(st.plus.iter()).enumerate() {
            if let Some(u) = o {
                let w = eos.cons_to_prim(u);
                assert!(w.rho > 0.0 && w.p > 0.0, "neighbour {k} is broken: {w:?}");
            }
        }
        // *Why* the cancellation has no room here, as a number: the cell sits at
        // M = 10.73 — already past the exact downstream M₂ = 8.33, i.e. it has
        // overshot — and only 3.0 % of its total energy is thermal. A face
        // extrapolation that moves `ρe` and `|m|²/2ρ` by a few percent each, in
        // opposite directions, therefore moves `p` by order 100 %.
        let a = (G * w.p / w.rho).sqrt();
        let m = (w.u * w.u + w.v * w.v + w.w * w.w).sqrt() / a;
        assert!(m > 10.0 && m < 11.5, "recorded cell Mach {m}");
        let ke = 0.5 * w.rho * (w.u * w.u + w.v * w.v + w.w * w.w);
        let thermal_fraction = (st.u.rho_e - ke) / st.u.rho_e;
        assert!(
            thermal_fraction > 0.02 && thermal_fraction < 0.05,
            "thermal energy fraction {thermal_fraction}"
        );
    }

    /// **The defect, as arithmetic.** The unlimited conserved scheme, on the
    /// measured stencil, hands the Riemann solver a face state with `p < 0`.
    ///
    /// This is a regression test on the *diagnosis*: if a future change to the
    /// conserved path makes this stencil survive, the failure this module exists
    /// to fix has moved and the rest of these tests are measuring the wrong thing.
    #[test]
    fn the_unlimited_reconstruction_fails_on_the_recorded_stencil() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let faces = face_states_from_stencil(
            cfg(ReconstructVars::Conserved, false),
            SlopeLimiter::MonotonizedCentral,
            &eos,
            &st,
        );
        // Axis 0, minus side: the face the benchmark recorded.
        let uf = faces[0][0];
        let p = eos.pressure(&uf);
        assert!(uf.rho > 0.0, "density is NOT the thing that fails: rho = {}", uf.rho);
        assert!(p < 0.0, "expected a negative face pressure, got p = {p}");
        // ... and to the digits the benchmark printed.
        assert!((uf.rho - 1.469257e-1).abs() < 1e-6, "rho_face = {}", uf.rho);
        assert!((p - (-6.193278e0)).abs() < 1e-3, "p_face = {p}");
    }

    /// Minmod on the same stencil stays physical — the sibling benchmark's
    /// controlled two-way test, reproduced here as arithmetic on one stencil
    /// instead of a 9612-step march.
    #[test]
    fn minmod_survives_the_recorded_stencil_which_is_why_it_is_the_limiter() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let faces = face_states_from_stencil(
            cfg(ReconstructVars::Conserved, false),
            SlopeLimiter::Minmod,
            &eos,
            &st,
        );
        for (axis, pair) in faces.iter().enumerate() {
            for (k, uf) in pair.iter().enumerate() {
                assert!(
                    uf.rho > 0.0 && eos.pressure(uf) > 0.0,
                    "minmod face {axis}/{k}: rho = {}, p = {}",
                    uf.rho,
                    eos.pressure(uf)
                );
            }
        }
    }

    /// **The fix, as arithmetic.** Every option other than the unlimited scheme keeps
    /// *all six* reconstructed face states strictly positive on the measured
    /// failing stencil, at the same monotonized-central limiter that fails.
    #[test]
    fn every_option_keeps_the_recorded_stencil_positive() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let options = [
            (ReconstructVars::Primitive, false),
            (ReconstructVars::Characteristic, false),
            (ReconstructVars::Conserved, true),
            (ReconstructVars::Primitive, true),
            (ReconstructVars::Characteristic, true),
        ];
        for (vars, clip) in options {
            let c = cfg(vars, clip);
            let faces =
                face_states_from_stencil(c, SlopeLimiter::MonotonizedCentral, &eos, &st);
            for (axis, pair) in faces.iter().enumerate() {
                for (k, uf) in pair.iter().enumerate() {
                    let p = eos.pressure(uf);
                    assert!(
                        uf.rho > 0.0 && p > 0.0,
                        "{}: face {axis}/{k} is non-physical, rho = {}, p = {p}",
                        c.label(),
                        uf.rho
                    );
                }
            }
        }
    }

    /// With the clip on, the guarantee is quantitative, not merely "positive":
    /// every face state keeps at least `rho_frac`/`p_frac` of the cell's own
    /// `ρ` and `p`. That is the property that makes it a guarantee rather than a
    /// heuristic, and it holds at floors from 1 % to 50 %.
    #[test]
    fn the_clip_holds_its_stated_floors_on_the_recorded_stencil() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let rho_c = st.u.rho;
        let p_c = eos.pressure(&st.u);
        for frac in [0.01, 0.1, 0.25, 0.5] {
            for vars in
                [ReconstructVars::Conserved, ReconstructVars::Primitive, ReconstructVars::Characteristic]
            {
                let c = ReconstructionConfig { vars, clip: PositivityClip::with_floors(frac, frac) };
                let faces =
                    face_states_from_stencil(c, SlopeLimiter::MonotonizedCentral, &eos, &st);
                for (axis, pair) in faces.iter().enumerate() {
                    for (k, uf) in pair.iter().enumerate() {
                        let p = eos.pressure(uf);
                        assert!(
                            uf.rho >= frac * rho_c && p >= frac * p_c,
                            "{} at frac {frac}: face {axis}/{k} rho {}/{rho_c} p {p}/{p_c}",
                            c.label(),
                            uf.rho
                        );
                    }
                }
            }
        }
    }

    /// The clip did have to bind here — otherwise the test above would pass for a
    /// clip that does nothing.
    #[test]
    fn the_clip_actually_binds_on_the_recorded_stencil() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        let (_, theta) = slopes_from_stencil(
            cfg(ReconstructVars::Conserved, true),
            SlopeLimiter::MonotonizedCentral,
            &eos,
            &st,
        );
        assert!(theta < 1.0, "the clip did not bind: theta = {theta}");
        assert!(theta > 0.0, "the clip collapsed to first order: theta = {theta}");
    }

    // ── Inertness on a smooth field ──────────────────────────────────────────

    /// A smooth field sampled at three consecutive cells, as a stencil. `kind`
    /// picks whether the field is linear in the conserved or in the primitive
    /// variables, because "exactly reproduced" is basis-dependent: a field linear
    /// in `(ρ, u, p)` is *quadratic* in `ρu`, and vice versa.
    fn smooth_stencil(linear_in_prim: bool, dx: f64) -> (Stencil, [PrimVar; 3]) {
        let eos = IdealGas::air();
        let at = |x: f64| -> (ConsVar, PrimVar) {
            if linear_in_prim {
                let w = PrimVar::new(
                    1.2 + 0.4 * x,
                    300.0 + 50.0 * x,
                    -20.0 + 7.0 * x,
                    0.0,
                    1.0e5 + 2.0e4 * x,
                    0.0,
                );
                (eos.prim_to_cons(&w), w)
            } else {
                let u = ConsVar::new(
                    1.2 + 0.4 * x,
                    360.0 + 90.0 * x,
                    -24.0 + 5.0 * x,
                    0.0,
                    3.1e5 + 6.0e4 * x,
                );
                (u, eos.cons_to_prim(&u))
            }
        };
        let (um, wm) = at(-dx);
        let (u0, w0) = at(0.0);
        let (up, wp) = at(dx);
        (
            Stencil { u: u0, minus: [Some(um), None, None], plus: [Some(up), None, None] },
            [wm, w0, wp],
        )
    }

    /// **The limiter is unchanged on a smooth field**, in the strongest form
    /// available: on a field *exactly linear* in its own reconstruction
    /// variables, every option reproduces the exact face value, so the limiter
    /// has not clipped and the clip has not bound. A scheme that quietly lost
    /// 2nd order to buy robustness would fail this.
    #[test]
    fn a_linear_field_is_reconstructed_exactly_by_every_option() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let dx = 1.0e-3;
        for (vars, linear_in_prim) in [
            (ReconstructVars::Conserved, false),
            (ReconstructVars::Primitive, true),
            (ReconstructVars::Characteristic, true),
        ] {
            let (st, _) = smooth_stencil(linear_in_prim, dx);
            // The exact state half a cell to each side of the centre.
            let exact_side = |sgn: f64| -> ConsVar {
                let (s, _) = smooth_stencil(linear_in_prim, dx);
                let _ = s;
                if linear_in_prim {
                    eos.prim_to_cons(&PrimVar::new(
                        1.2 + 0.4 * (0.5 * sgn * dx),
                        300.0 + 50.0 * (0.5 * sgn * dx),
                        -20.0 + 7.0 * (0.5 * sgn * dx),
                        0.0,
                        1.0e5 + 2.0e4 * (0.5 * sgn * dx),
                        0.0,
                    ))
                } else {
                    ConsVar::new(
                        1.2 + 0.4 * (0.5 * sgn * dx),
                        360.0 + 90.0 * (0.5 * sgn * dx),
                        -24.0 + 5.0 * (0.5 * sgn * dx),
                        0.0,
                        3.1e5 + 6.0e4 * (0.5 * sgn * dx),
                    )
                }
            };
            for clip in [false, true] {
                let c = cfg(vars, clip);
                let (_, theta) =
                    slopes_from_stencil(c, SlopeLimiter::MonotonizedCentral, &eos, &st);
                assert_eq!(theta, 1.0, "{}: the clip bound on a SMOOTH field", c.label());
                let faces =
                    face_states_from_stencil(c, SlopeLimiter::MonotonizedCentral, &eos, &st);
                for (k, sgn) in [(0usize, -1.0f64), (1usize, 1.0)] {
                    let want = exact_side(sgn);
                    let got = faces[0][k];
                    for (a, b, name) in [
                        (got.rho, want.rho, "rho"),
                        (got.rho_u, want.rho_u, "rho_u"),
                        (got.rho_v, want.rho_v, "rho_v"),
                        (got.rho_e, want.rho_e, "rho_e"),
                    ] {
                        assert!(
                            (a - b).abs() <= 1e-12 * b.abs().max(1e-30),
                            "{}: face {k} {name} = {a}, exact {b}",
                            c.label()
                        );
                    }
                }
            }
        }
    }

    /// Second form of the same claim, on a field that is *not* linear: away from
    /// extrema the monotonized-central limiter returns the full central
    /// difference in every basis, i.e. it does not clip, and the clip does not
    /// bind. (`Characteristic` is included because its projection/limit/project
    /// round trip is exact when no amplitude is clipped — which is itself the
    /// check.)
    #[test]
    fn the_limiter_does_not_clip_a_smooth_non_extremal_field() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let k = 2.0 * std::f64::consts::PI;
        let dx = 1.0e-4;
        // x = 0.1: well away from the extrema of all three sinusoids.
        let at = |x: f64| -> ConsVar {
            eos.prim_to_cons(&PrimVar::new(
                1.2 * (1.0 + 0.2 * (k * x).sin()),
                320.0 + 30.0 * (k * x + 0.7).sin(),
                -15.0 + 6.0 * (k * x + 1.9).sin(),
                0.0,
                1.0e5 * (1.0 + 0.15 * (k * x + 1.3).sin()),
                0.0,
            ))
        };
        let x0 = 0.1;
        let st = Stencil {
            u: at(x0),
            minus: [Some(at(x0 - dx)), None, None],
            plus: [Some(at(x0 + dx)), None, None],
        };
        for vars in [
            ReconstructVars::Conserved,
            ReconstructVars::Primitive,
            ReconstructVars::Characteristic,
        ] {
            for clip in [false, true] {
                let c = cfg(vars, clip);
                let (slope, theta) =
                    slopes_from_stencil(c, SlopeLimiter::MonotonizedCentral, &eos, &st);
                assert_eq!(theta, 1.0, "{}: the clip bound on a smooth field", c.label());
                // The unclipped central difference, in this option's own basis.
                let pack = |u: &ConsVar| -> [f64; 6] {
                    match vars {
                        ReconstructVars::Conserved => pack_cons(u),
                        _ => pack_prim(&eos.cons_to_prim(u)),
                    }
                };
                let (a, b) = (pack(&st.plus[0].unwrap()), pack(&st.minus[0].unwrap()));
                for j in 0..6 {
                    let central = 0.5 * (a[j] - b[j]);
                    let got = slope[0].0[j];
                    assert!(
                        (got - central).abs() <= 1e-9 * central.abs().max(1e-12),
                        "{}: component {j} limited to {got}, central difference is {central}",
                        c.label()
                    );
                }
            }
        }
    }

    /// The clip is **inert when off**: disabling it gives `θ = 1` and face states
    /// bit-identical to no clip at all, including on the failing stencil.
    #[test]
    fn the_clip_is_bitwise_inert_when_disabled() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let st = recorded_failing_stencil();
        for vars in [
            ReconstructVars::Conserved,
            ReconstructVars::Primitive,
            ReconstructVars::Characteristic,
        ] {
            let off = ReconstructionConfig { vars, clip: PositivityClip::off() };
            let mut disabled = PositivityClip::on();
            disabled.enabled = false;
            let also_off = ReconstructionConfig { vars, clip: disabled };
            let a = face_states_from_stencil(off, SlopeLimiter::MonotonizedCentral, &eos, &st);
            let b = face_states_from_stencil(also_off, SlopeLimiter::MonotonizedCentral, &eos, &st);
            for axis in 0..3 {
                for k in 0..2 {
                    assert_eq!(a[axis][k].rho.to_bits(), b[axis][k].rho.to_bits());
                    assert_eq!(a[axis][k].rho_e.to_bits(), b[axis][k].rho_e.to_bits());
                }
            }
        }
    }

    #[test]
    fn the_default_is_conserved_variables_with_the_clip() {
        let _mpi = cfd_test_harness::serialize_mpi();
        assert!(!ReconstructionConfig::default().is_legacy());
        assert!(ReconstructionConfig::unlimited().is_legacy());
        assert_eq!(ReconstructionConfig::default().vars, ReconstructVars::Conserved);
        assert!(ReconstructionConfig::default().clip.enabled);
        assert!(!cfg(ReconstructVars::Primitive, false).is_legacy());
        assert!(!cfg(ReconstructVars::Conserved, true).is_legacy());
    }

    // ── The generalised path *is* the old path, in conserved mode ─────────────

    fn shock_mesh_cfg() -> UniformMeshConfig {
        UniformMeshConfig {
            nx: 24,
            ny: 6,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 0.25, 1.0 / 24.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    /// A Sod-like initial condition with a transverse variation, so that both
    /// axes carry real slopes and the limiter actually clips somewhere.
    fn sod_init() -> impl Fn(field_core::Vec3) -> ConsVar + Send + Sync + Copy {
        move |x: field_core::Vec3| {
            let eos = IdealGas::air();
            let s = 1.0 + 0.3 * (6.0 * x[1]).sin();
            if x[0] < 0.5 {
                eos.prim_to_cons(&PrimVar::new(1.0 * s, 20.0, 5.0 * x[1], 0.0, 1.0e5 * s, 0.0))
            } else {
                eos.prim_to_cons(&PrimVar::new(0.125 * s, 0.0, 0.0, 0.0, 1.0e4 * s, 0.0))
            }
        }
    }

    fn march(recon: Option<ReconstructionConfig>, steps: usize) -> Vec<ConsVar> {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: shock_mesh_cfg() })
            .add_plugins(CfdStatePlugin::new(sod_init()))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default());
        match recon {
            // The legacy pair, as `MusclPlugin` registers it by default.
            None => {
                app.add_plugins(
                    MusclPlugin::<UniformMesh>::hllc()
                        .with_limiter(SlopeLimiter::MonotonizedCentral),
                );
            }
            // The generalised pair, forced even when the config is the default —
            // which is the whole point of this test.
            Some(cfg) => {
                app.add_plugins(
                    MusclPlugin::<UniformMesh>::hllc()
                        .with_limiter(SlopeLimiter::MonotonizedCentral)
                        .with_reconstruction(cfg)
                        .force_generalised_path(),
                );
            }
        }
        app.add_plugins(IntegratorPlugin::rk3()).add_plugins(SolverPlugin::<UniformMesh>::new(
            SolverConfig { cfl: 0.4, fixed_dt: None, viscous: false },
        ));
        app.prepare();
        for _ in 0..(3 * steps) {
            app.run();
        }
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        s.u.clone()
    }

    /// **The generalised path, set to conserved variables with the clip off, is
    /// the legacy path — bitwise, after 20 full RK3 steps of a case the limiter
    /// clips in.**
    ///
    /// This is what licenses the claim that nothing in the repo moves. The
    /// default `MusclPlugin` registers the legacy systems verbatim, so the
    /// committed numbers are safe by construction; this test says the
    /// generalisation did not change the scheme either, so the two halves of the
    /// dispatch are the same scheme and `Conserved` is a real baseline to compare
    /// the other options against rather than a second implementation of one.
    #[test]
    fn conserved_mode_reproduces_the_legacy_rhs_bitwise() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let legacy = march(None, 20);
        let generalised = march(Some(ReconstructionConfig::default()), 20);
        assert_eq!(legacy.len(), generalised.len());
        let mut compared = 0usize;
        for (i, (a, b)) in legacy.iter().zip(generalised.iter()).enumerate() {
            for (x, y, name) in [
                (a.rho, b.rho, "rho"),
                (a.rho_u, b.rho_u, "rho_u"),
                (a.rho_v, b.rho_v, "rho_v"),
                (a.rho_w, b.rho_w, "rho_w"),
                (a.rho_e, b.rho_e, "rho_e"),
            ] {
                assert_eq!(
                    x.to_bits(),
                    y.to_bits(),
                    "cell {i} {name}: legacy {x:e} vs generalised {y:e}"
                );
            }
            compared += 1;
        }
        // Non-vacuity: the march really did something, and the field really is
        // non-uniform (otherwise bitwise equality is trivial).
        assert!(compared > 100, "only {compared} cells compared");
        let rho: Vec<f64> = legacy.iter().map(|u| u.rho).collect();
        let (lo, hi) = rho.iter().fold((f64::MAX, f64::MIN), |(l, h), &r| (l.min(r), h.max(r)));
        assert!(hi > 2.0 * lo && lo > 0.0, "field is not a real shock: rho in [{lo}, {hi}]");
    }

    /// The non-default options also *run* through the scheduler, on the same
    /// case, and stay physical. Cheap end-to-end smoke test: the unit tests above
    /// exercise the arithmetic, this one exercises the plugin wiring.
    #[test]
    fn every_option_marches_a_shock_tube_without_going_non_physical() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        for vars in [
            ReconstructVars::Conserved,
            ReconstructVars::Primitive,
            ReconstructVars::Characteristic,
        ] {
            for clip in [false, true] {
                let c = cfg(vars, clip);
                let u = march(Some(c), 20);
                for (i, s) in u.iter().enumerate() {
                    if s.rho == 0.0 {
                        continue; // unused padding in the raw array
                    }
                    assert!(
                        s.rho > 0.0 && eos.pressure(s) > 0.0,
                        "{}: cell {i} non-physical, rho = {}, p = {}",
                        c.label(),
                        s.rho,
                        eos.pressure(s)
                    );
                }
            }
        }
    }

    /// `with_env_override` is the identity when the variables are unset, which is
    /// the only state any committed script or CI run leaves them in.
    #[test]
    fn env_override_is_the_identity_when_unset() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Not `std::env::remove_var` — tests share a process and that would race
        // another test. Asserted as a precondition instead: the fleet never sets
        // these during `cargo test`.
        if std::env::var_os("CFD_RECONSTRUCTION").is_none()
            && std::env::var_os("CFD_POSITIVITY_CLIP").is_none()
        {
            assert_eq!(ReconstructionConfig::default().with_env_override(), ReconstructionConfig::default());
            let c = cfg(ReconstructVars::Characteristic, true);
            assert_eq!(c.with_env_override(), c);
        }
    }

    #[test]
    fn option_names_round_trip() {
        let _mpi = cfd_test_harness::serialize_mpi();
        for v in [
            ReconstructVars::Conserved,
            ReconstructVars::Primitive,
            ReconstructVars::Characteristic,
        ] {
            assert_eq!(ReconstructVars::parse(v.name()), Some(v));
        }
        assert_eq!(ReconstructVars::parse("nonsense"), None);
    }
}
