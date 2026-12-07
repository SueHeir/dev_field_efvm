//! Case definition, mesh-generic solver wiring, and centreline diagnostics for
//! the sonic underexpanded free-jet Mach-disk benchmark.
//!
//! Everything in here is generic over the FIELD mesh type (`CartesianMesh`), so
//! the uniform-grid run and the p4est-AMR run execute **the same physics code**
//! — that is what makes the AMR-vs-uniform comparison in the README meaningful.

use cfd_boundary::{boundary_system, BoundaryRegistry, SlipWall, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    cfl_generic_system, compute_slopes_system, halo_system, muscl_flux_system, update_system,
    zero_rhs_system, MusclSlopes, Rk3Integrator, RiemannFluxResource, SlopeLimiter, SolverConfig,
    SolverState, TimeIntegratorResource,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    register_field_data, BoundarySide, CartesianMesh, CommPlugin, FieldRegistry,
    FieldRegistryPlugin, FvMesh, MeshScheduleSet, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};
use std::sync::Arc;

// ─── Physical constants of the case ──────────────────────────────────────────

/// Orifice (sonic throat) diameter, metres. All lengths are reported as x/D*.
pub const D_STAR: f64 = 1.0e-3;
/// Stagnation (plenum) pressure, Pa. Ambient is p0 / PR.
pub const P0: f64 = 1.0e6;
/// Stagnation temperature, K. The ambient gas is at the same temperature.
pub const T0: f64 = 300.0;

/// Correlation constant from Crist, Sherman & Glass (1966), AIAA J. 4(1):68–71.
/// Their Eq. (3) is `p0/p_inf ~= 2.4 (x_M/D_j)^2`, i.e. `x_M/D_j = (1/sqrt(2.4)) sqrt(p0/p_inf)`.
pub const C_CRIST: f64 = 0.645_497_224_367_903; // 1/sqrt(2.4)
/// Correlation constant from Ashkenas & Sherman (1966), NASA-CR-60423, Eq. (5):
/// `x_M/D = 0.67 (p0/p1)^(1/2)`, independent of gamma, for 15 <= p0/p1 <= 17 000.
pub const C_ASHKENAS: f64 = 0.67;
/// Midpoint of the two primary-source constants; used only to *size the domain*.
pub const C_MID: f64 = 0.5 * (C_CRIST + C_ASHKENAS);

/// Ashkenas & Sherman (1966) Table 1 constants for the centreline Mach-number
/// fitting formula, Eq. (1), at gamma = 1.4 (air).
pub const AS_A_GAMMA14: f64 = 3.65;
pub const AS_X0_OVER_D_GAMMA14: f64 = 0.40;
/// Ashkenas & Sherman Table 1: the two-term formula `Eq. (1)` is only claimed
/// accurate for `x > x_min_2T`, which is `6D` at gamma = 1.4.
pub const AS_X_MIN_2T_GAMMA14: f64 = 6.0;

/// Ashkenas & Sherman (1966) Eq. (1): centreline Mach number of a free jet,
/// `M = A((x-x0)/D)^(g-1) - 0.5((g+1)/(g-1)) [A((x-x0)/D)^(g-1)]^-1`.
pub fn ashkenas_sherman_centreline_mach(x_over_d: f64, gamma: f64, a: f64, x0_over_d: f64) -> f64 {
    let s = x_over_d - x0_over_d;
    if s <= 0.0 {
        return f64::NAN;
    }
    let t = a * s.powf(gamma - 1.0);
    t - 0.5 * ((gamma + 1.0) / (gamma - 1.0)) / t
}

// ─── Case geometry ───────────────────────────────────────────────────────────

/// Everything the mesh builders and the plenum forcing need.
#[derive(Clone, Copy, Debug)]
pub struct Case {
    /// Overall pressure ratio p0 / p_ambient.
    pub pressure_ratio: f64,
    /// Cells across the nominal orifice diameter at the finest level.
    pub cells_per_d: usize,
    /// Domain: x from `-X_PLENUM` to `lx`, y and z from 0 to `r_max` (metres).
    pub lx: f64,
    pub r_max: f64,
}

/// Axial thickness of the clamped nozzle block upstream of the exit plane x = 0.
pub const X_PLENUM: f64 = 2.0 * D_STAR;

impl Case {
    pub fn new(pressure_ratio: f64, cells_per_d: usize) -> Self {
        // Size the box from the *expected* standoff so every pressure ratio gets
        // the same relative resolution and margin. (The domain is sized by the
        // correlation; the answer is never taken from it.)
        let xm = C_MID * pressure_ratio.sqrt() * D_STAR;
        let lx = (1.35 * xm).max(4.5 * D_STAR);
        let r_max = (0.50 * xm).max(1.8 * D_STAR);
        Self { pressure_ratio, cells_per_d, lx, r_max }
    }

    pub fn p_ambient(&self) -> f64 {
        P0 / self.pressure_ratio
    }
    pub fn rho_ambient(&self) -> f64 {
        self.p_ambient() / (287.058 * T0)
    }
    /// Finest cell size (metres).
    pub fn h_fine(&self) -> f64 {
        D_STAR / self.cells_per_d as f64
    }
    /// Expected standoff, in D*, from the midpoint correlation (domain sizing only).
    pub fn xm_expected_over_d(&self) -> f64 {
        C_MID * self.pressure_ratio.sqrt()
    }

    /// Sonic (M = 1) throat state imposed inside the orifice disk.
    pub fn throat_prim(&self) -> PrimVar {
        let g = 1.4;
        let t_star = T0 * 2.0 / (g + 1.0);
        let p_star = P0 * (2.0 / (g + 1.0f64)).powf(g / (g - 1.0));
        let rho_star = p_star / (287.058 * t_star);
        let u_star = (g * 287.058 * t_star).sqrt();
        PrimVar::new(rho_star, u_star, 0.0, 0.0, p_star, t_star)
    }

    pub fn ambient_prim(&self) -> PrimVar {
        PrimVar::new(self.rho_ambient(), 0.0, 0.0, 0.0, self.p_ambient(), T0)
    }
}

/// The clamped nozzle block: `x < 0`. Inside the orifice radius the cell is held
/// at the sonic throat state; outside it is held at quiescent ambient, which
/// models a flush (180 deg) nozzle face backed by an infinite ambient reservoir.
/// Crist et al. (1966) measured Mach-disk location to be insensitive to nozzle
/// lip geometry, which is what licenses this simplification.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum PlenumZone {
    Orifice,
    Face,
    Flow,
}

#[inline]
pub fn plenum_zone(p: Vec3) -> PlenumZone {
    if p[0] >= 0.0 {
        return PlenumZone::Flow;
    }
    let r = (p[1] * p[1] + p[2] * p[2]).sqrt();
    if r < 0.5 * D_STAR {
        PlenumZone::Orifice
    } else {
        PlenumZone::Face
    }
}

// ─── Forcing system ──────────────────────────────────────────────────────────

/// Resource holding the two clamped conserved states.
pub struct Plenum {
    pub throat: ConsVar,
    pub ambient: ConsVar,
}

/// `PostUpdate`: re-impose the clamped nozzle block after every RK substage.
pub fn plenum_system<M: FvMesh>(mesh: Res<M>, reg: Res<FieldRegistry>, plenum: Res<Plenum>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        match plenum_zone(mesh.cell_centroid(c)) {
            PlenumZone::Orifice => state.u[c] = plenum.throat,
            PlenumZone::Face => state.u[c] = plenum.ambient,
            PlenumZone::Flow => {}
        }
    }
}

// ─── Generic wiring ──────────────────────────────────────────────────────────

/// Build the App for any Cartesian FIELD mesh (uniform or p4est forest).
///
/// Physics: inviscid Euler, HLLC flux, MUSCL (monotonized-central limiter)
/// reconstruction, TVD-RK3 in time. Boundaries: slip (symmetry) on y = 0 and
/// z = 0, zero-gradient everywhere else.
pub fn build_app<M: CartesianMesh>(mesh: M, case: &Case, cfl: f64, limiter: SlopeLimiter) -> App {
    let eos = IdealGas::air();
    let ambient = eos.prim_to_cons(&case.ambient_prim());
    let throat = eos.prim_to_cons(&case.throat_prim());

    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.add_plugins(FieldRegistryPlugin);
    app.add_resource(mesh);
    app.add_resource(EosResource(Arc::new(eos)));
    app.add_resource(RiemannFluxResource(Arc::new(Hllc)));
    app.add_resource(TimeIntegratorResource(Arc::new(Rk3Integrator)));
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl, fixed_dt: None, viscous: false });
    app.add_resource(MusclSlopes::default());
    app.add_resource(limiter);
    app.add_resource(Plenum { throat, ambient });
    app.add_resource(SlopeGuardStats::default());
    app.add_resource(
        BoundaryRegistry::default()
            .with(BoundarySide::XLo, SupersonicOutflow)
            .with(BoundarySide::XHi, SupersonicOutflow)
            .with(BoundarySide::YLo, SlipWall) // symmetry plane
            .with(BoundarySide::YHi, SupersonicOutflow)
            .with(BoundarySide::ZLo, SlipWall) // symmetry plane
            .with(BoundarySide::ZHi, SupersonicOutflow),
    );
    register_field_data!(app, CfdState::default());

    app.add_setup_system(field_core::resize_fields::<M>, grass_app::ScheduleSetupSet::Setup);
    app.add_update_system(cfl_generic_system::<M>, MeshScheduleSet::Setup);
    app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
    app.add_update_system(boundary_system::<M>, MeshScheduleSet::Boundary);
    app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
    app.add_update_system(compute_slopes_system::<M>, MeshScheduleSet::PreFlux);
    // Registered after the slopes, in the same set: systems with no relative
    // constraint run in registration order, and the assert inside the guard
    // fires if that ever stops being true.
    app.add_update_system(slope_positivity_guard_system::<M>, MeshScheduleSet::PreFlux);
    app.add_update_system(muscl_flux_system::<M>, MeshScheduleSet::Flux);
    app.add_update_system(update_system, MeshScheduleSet::Update);
    app.add_update_system(plenum_system::<M>, MeshScheduleSet::PostUpdate);
    app
}

/// Fill the initial condition: quiescent ambient everywhere, with the clamped
/// nozzle block already imposed.
pub fn initialise<M: FvMesh>(app: &mut App) {
    let (ambient, throat) = {
        let p = app.get_resource_ref::<Plenum>().unwrap();
        (p.ambient, p.throat)
    };
    let mesh = app.get_resource_ref::<M>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let mut state = reg.get_mut::<CfdState>().unwrap();
    for c in 0..mesh.n_cells_total() {
        state.u[c] = match plenum_zone(mesh.cell_centroid(c)) {
            PlenumZone::Orifice => throat,
            PlenumZone::Face => ambient,
            PlenumZone::Flow => ambient,
        };
    }
}

// ─── Diagnostics ─────────────────────────────────────────────────────────────

/// One centreline sample.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct Sample {
    pub x_over_d: f64,
    pub mach: f64,
    pub p_over_pa: f64,
    pub rho: f64,
}

/// Effective orifice diameter of the *discrete* staircase orifice: the diameter
/// of the circle whose area equals the clamped orifice area. This is the length
/// the jet actually issues from on a Cartesian grid, and it converges to `D*`
/// as the mesh is refined. Computed over the quarter domain, so the counted
/// area is multiplied by 4.
pub fn effective_orifice_diameter<M: FvMesh>(mesh: &M, h_fine: f64) -> f64 {
    let mut n = 0usize;
    // Count orifice cells in exactly one axial layer of the clamped block, the
    // one adjacent to the exit plane.
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.cell_centroid(c);
        if p[0] <= -h_fine || p[0] >= 0.0 {
            continue;
        }
        if plenum_zone(p) == PlenumZone::Orifice {
            n += 1;
        }
    }
    let area = 4.0 * n as f64 * h_fine * h_fine;
    2.0 * (area / std::f64::consts::PI).sqrt()
}

/// Extract the near-axis cell column, as `(cell index, x/D_ref)` sorted by x.
///
/// Works on any mesh: a cell is "on the axis" when its centre lies within 0.75
/// of its own cell size of the axis, which selects exactly the first cell off
/// each of the two symmetry planes, at whatever refinement level is local there.
pub fn axis_column<M: FvMesh>(mesh: &M, d_ref: f64) -> Vec<(usize, f64)> {
    let mut out: Vec<(usize, f64)> = Vec::new();
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.cell_centroid(c);
        if p[0] <= 0.0 {
            continue;
        }
        let h = mesh.cell_volume(c).cbrt();
        let r = (p[1] * p[1] + p[2] * p[2]).sqrt();
        if r > 0.75 * h {
            continue;
        }
        out.push((c, p[0] / d_ref));
    }
    out.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    out
}

/// Sample the centreline profile from the current state.
pub fn centreline(
    column: &[(usize, f64)],
    state: &CfdState,
    eos: &IdealGas,
    p_ambient: f64,
) -> Vec<Sample> {
    column
        .iter()
        .map(|&(c, x_over_d)| {
            let u = state.u[c];
            let prim = eos.cons_to_prim(&u);
            let a = eos.sound_speed(&u);
            Sample {
                x_over_d,
                mach: if a > 0.0 { prim.velocity_magnitude() / a } else { 0.0 },
                p_over_pa: prim.p / p_ambient,
                rho: prim.rho,
            }
        })
        .collect()
}

/// Result of locating the Mach disk on a centreline profile.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct MachDisk {
    /// Standoff from the steepest centreline Mach collapse (the shock centre).
    pub x_over_d_steepest: f64,
    /// Standoff from the first downward M = 1 crossing after the Mach peak.
    pub x_over_d_sonic: f64,
    /// Peak centreline Mach number upstream of the collapse.
    pub mach_peak: f64,
    /// Minimum centreline Mach number in the 3 D downstream of the collapse.
    pub mach_post: f64,
}

/// Locate the Mach disk from the centreline Mach-number collapse.
///
/// `x_M` is taken as the centre of the captured shock, i.e. the axial location
/// of the steepest negative `dM/dx`, refined to sub-cell accuracy by a parabolic
/// fit. This matches the experimental convention: Crist et al. (1966) measured
/// "the middle of the shock" on their schlieren images, and Ashkenas & Sherman
/// (1966) identified "the center of a broad impact pressure dip".
pub fn locate_mach_disk(profile: &[Sample], x_search_min: f64) -> Option<MachDisk> {
    if profile.len() < 7 {
        return None;
    }
    // Peak Mach number (start of the collapse) must be clearly supersonic.
    let (mut ipeak, mut mpeak) = (0usize, 0.0f64);
    for (i, s) in profile.iter().enumerate() {
        if s.x_over_d >= x_search_min && s.mach > mpeak {
            mpeak = s.mach;
            ipeak = i;
        }
    }
    if mpeak < 1.5 {
        return None;
    }
    // Steepest negative dM/dx downstream of the peak.
    let mut best = (usize::MAX, 0.0f64);
    for i in (ipeak + 1)..(profile.len() - 1) {
        let dx = profile[i + 1].x_over_d - profile[i - 1].x_over_d;
        if dx <= 0.0 {
            continue;
        }
        let slope = (profile[i + 1].mach - profile[i - 1].mach) / dx;
        if slope < best.1 {
            best = (i, slope);
        }
    }
    let i = best.0;
    if i == usize::MAX || i == 0 || i + 1 >= profile.len() {
        return None;
    }
    // Parabolic refinement on the three slope samples around the minimum.
    let slope_at = |j: usize| -> f64 {
        (profile[j + 1].mach - profile[j - 1].mach)
            / (profile[j + 1].x_over_d - profile[j - 1].x_over_d)
    };
    let x_steep = if i >= 2 && i + 2 < profile.len() {
        let (sm, s0, sp) = (slope_at(i - 1), slope_at(i), slope_at(i + 1));
        let denom = sm - 2.0 * s0 + sp;
        let dx = profile[i + 1].x_over_d - profile[i - 1].x_over_d;
        let delta = if denom.abs() > 1e-30 { 0.5 * (sm - sp) / denom } else { 0.0 };
        profile[i].x_over_d + delta.clamp(-1.0, 1.0) * 0.5 * dx
    } else {
        profile[i].x_over_d
    };

    // First downward M = 1 crossing after the peak.
    let mut x_sonic = f64::NAN;
    for j in ipeak..(profile.len() - 1) {
        if profile[j].mach >= 1.0 && profile[j + 1].mach < 1.0 {
            let (x0, x1) = (profile[j].x_over_d, profile[j + 1].x_over_d);
            let (m0, m1) = (profile[j].mach, profile[j + 1].mach);
            x_sonic = x0 + (1.0 - m0) * (x1 - x0) / (m1 - m0);
            break;
        }
    }

    // Minimum Mach number within 3 D downstream of the shock.
    let mach_post = profile
        .iter()
        .filter(|s| s.x_over_d > x_steep && s.x_over_d < x_steep + 3.0)
        .map(|s| s.mach)
        .fold(f64::INFINITY, f64::min);

    Some(MachDisk {
        x_over_d_steepest: x_steep,
        x_over_d_sonic: x_sonic,
        mach_peak: mpeak,
        mach_post: if mach_post.is_finite() { mach_post } else { f64::NAN },
    })
}

/// Compare the simulated centreline Mach decay with Ashkenas & Sherman Eq. (1)
/// over the window where that two-term fit is claimed valid (`x > 6D` at
/// gamma = 1.4) and the flow is still in the inviscid expansion (upstream of
/// 0.75 x_M). Returns `(n_samples, mean_relative_error, rms_relative_error)`.
pub fn mach_decay_error(profile: &[Sample], xm_over_d: f64) -> (usize, f64, f64) {
    let lo = AS_X_MIN_2T_GAMMA14;
    let hi = 0.75 * xm_over_d;
    let mut n = 0usize;
    let (mut sum, mut sum2) = (0.0f64, 0.0f64);
    for s in profile.iter().filter(|s| s.x_over_d >= lo && s.x_over_d <= hi) {
        let m_ref =
            ashkenas_sherman_centreline_mach(s.x_over_d, 1.4, AS_A_GAMMA14, AS_X0_OVER_D_GAMMA14);
        if !m_ref.is_finite() || m_ref <= 0.0 {
            continue;
        }
        let e = (s.mach - m_ref) / m_ref;
        n += 1;
        sum += e;
        sum2 += e * e;
    }
    if n == 0 {
        (0, f64::NAN, f64::NAN)
    } else {
        (n, sum / n as f64, (sum2 / n as f64).sqrt())
    }
}

// ─── Positivity-admissible slope guard ───────────────────────────────────────
//
// WHY THIS EXISTS. `cfd_solver::compute_slopes_system` limits the slope of each
// *conserved* variable independently with a TVD limiter, and its own doc comment
// is explicit that it "does not re-check the reconstructed face value, so it is
// stable rather than provably monotone". Independently limiting `rho`, `rho u`
// and `rho E` bounds each of them, but it does **not** bound the nonlinear
// function of them that the flux actually needs:
//
//     p = (gamma - 1) (rho E - |m|^2 / (2 rho))
//
// In a strongly underexpanded jet the centreline reaches M ~ 10-20, where
// p / (rho u^2) = 1 / (gamma M^2) is a few parts in a thousand: the pressure is
// the small difference of two large numbers. A perfectly TVD slope in each
// conserved component is then easily large enough to make that difference
// negative at a face, which hands HLLC a state with p < 0 and the run is over.
// That is exactly what happened on the first pass of this benchmark: p0/pa = 100
// at D*/h = 12 and every run at p0/pa = 1000 and 5000 ended with a dead
// centreline (`rho`, `p` non-finite everywhere), while the coarser, lower-Mach
// runs at the same CFL were fine. Finer mesh and higher pressure ratio both make
// the slope bigger relative to the pressure, which is the signature of this
// failure and not of a timestep that is too large.
//
// WHAT IT DOES. After the slopes are built, for every local cell and each axis
// independently, it finds the largest `theta` in [0, 1] such that BOTH half-cell
// extrapolations `u +- 0.5 theta s_axis` have `rho > 0` and `p > 0`, and scales
// that axis's slope by it. The admissible set `{rho > 0, rho E - |m|^2/(2 rho) >
// 0}` is convex and contains the cell average, so the admissible `theta` form an
// interval `[0, theta*]` and bisection converges to it; `theta = 1` is tested
// first, so a cell that was already fine costs six inequality checks and no
// bisection. `theta = 0` is first order on that axis, which is the standard
// fallback and is what the limiter already does on a rank-boundary axis.
//
// WHAT IT IS NOT. It is not a floor, a clip, or a fix-up of the solution. The
// state array is never touched. This constrains only the *reconstruction*, which
// is a free choice of the numerical method — the same kind of choice as picking
// minmod over monotonized-central. Nothing here can hide a solution that goes
// non-physical: `SlopeGuardStats` also scans the cell averages themselves every
// call and records `min rho`, `min p` and the first step at which either went
// non-positive, and those are written to the JSON and reported.
//
// SCOPE. Deliberately local to this benchmark rather than pushed into
// `cfd_solver`, so it cannot change any other benchmark's numbers in the same
// PR. It is a promotion candidate; see the FOLLOWUP in the PR.

/// Running record of what the slope guard did, and of whether the cell averages
/// themselves ever left the physically admissible set.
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
fn cons_admissible(u: &ConsVar) -> bool {
    if u.rho.is_nan() || u.rho <= 0.0 {
        return false;
    }
    let ke = 0.5 * (u.rho_u * u.rho_u + u.rho_v * u.rho_v + u.rho_w * u.rho_w) / u.rho;
    u.rho_e - ke > 0.0
}

#[inline]
fn scaled(u: ConsVar, s: &ConsVar, f: f64) -> ConsVar {
    ConsVar::new(
        u.rho + f * s.rho,
        u.rho_u + f * s.rho_u,
        u.rho_v + f * s.rho_v,
        u.rho_w + f * s.rho_w,
        u.rho_e + f * s.rho_e,
    )
}

/// Largest `theta` in [0, 1] keeping both `u +- 0.5 theta s` admissible.
/// Bisection, because the admissible set is convex in the conserved variables.
fn admissible_theta(u: ConsVar, s: &ConsVar) -> f64 {
    let ok = |t: f64| cons_admissible(&scaled(u, s, 0.5 * t)) && cons_admissible(&scaled(u, s, -0.5 * t));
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

/// `PreFlux`, registered immediately after `compute_slopes_system`: scale each
/// axis's slope so the half-cell reconstructions it feeds `muscl_flux_system`
/// have positive density and positive pressure.
pub fn slope_positivity_guard_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    mut slopes: ResMut<MusclSlopes>,
    mut stats: ResMut<SlopeGuardStats>,
) {
    let n = mesh.n_cells_total();
    // Ordering proof, not decoration: `compute_slopes_system` resizes the slope
    // buffer to `n_cells_total()`, and `MusclSlopes::default()` is empty. If this
    // system were ever scheduled before it, the length would be 0 on the first
    // call and this assert fires instead of the guard silently doing nothing.
    assert_eq!(
        slopes.0.len(),
        n,
        "slope_positivity_guard_system ran before compute_slopes_system \
         (slope buffer has {} entries, mesh has {n} cells)",
        slopes.0.len()
    );
    let eos: &dyn Eos = &*eos.0;
    let state = reg.expect_mut::<CfdState>("CfdState not registered");

    stats.calls += 1;
    let mut bad = 0u64;
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = state.u[c];
        // Scan the cell average itself. This is the honesty check: the guard
        // constrains reconstruction only, so if the *solution* goes non-physical
        // it must still be visible, and it is recorded here.
        if u.rho.is_finite() {
            stats.min_rho = stats.min_rho.min(u.rho);
        }
        let p = eos.pressure(&u);
        if p.is_finite() {
            stats.min_p = stats.min_p.min(p);
        }
        if !cons_admissible(&u) {
            bad += 1;
            continue; // nothing admissible to reconstruct from; leave slopes alone
        }
        for axis in 0..3 {
            let s = slopes.0[c][axis];
            if s == ConsVar::ZERO {
                continue;
            }
            let theta = admissible_theta(u, &s);
            if theta < 1.0 {
                stats.axes_limited += 1;
                stats.min_theta = stats.min_theta.min(theta);
                if theta == 0.0 {
                    stats.axes_zeroed += 1;
                    slopes.0[c][axis] = ConsVar::ZERO;
                } else {
                    slopes.0[c][axis] = ConsVar::new(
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
mod guard_tests {
    use super::*;
    use cfd_eos::{Eos, IdealGas};

    /// A hypersonic conserved state, built from primitives so `p` is exact.
    fn hypersonic(mach: f64) -> ConsVar {
        let eos = IdealGas::air();
        let (p, t): (f64, f64) = (1.0e3, 60.0);
        let rho = p / (287.058 * t);
        let a = (1.4 * 287.058 * t).sqrt();
        eos.prim_to_cons(&PrimVar::new(rho, mach * a, 0.0, 0.0, p, t))
    }

    #[test]
    fn admissible_rejects_nan_and_zero_density() {
        assert!(!cons_admissible(&ConsVar::new(f64::NAN, 0.0, 0.0, 0.0, 1.0)));
        assert!(!cons_admissible(&ConsVar::new(0.0, 0.0, 0.0, 0.0, 1.0)));
        assert!(!cons_admissible(&ConsVar::new(-1.0, 0.0, 0.0, 0.0, 1.0)));
        // rho > 0 but all of the energy is kinetic: p = 0, not admissible.
        let u = ConsVar::new(1.0, 2.0, 0.0, 0.0, 2.0);
        assert!(!cons_admissible(&u));
        assert!(cons_admissible(&hypersonic(10.0)));
    }

    #[test]
    fn a_harmless_slope_is_left_alone() {
        let u = hypersonic(10.0);
        // 1 % of the state in every component: nowhere near the admissible edge.
        let s = ConsVar::new(0.01 * u.rho, 0.01 * u.rho_u, 0.0, 0.0, 0.01 * u.rho_e);
        assert_eq!(admissible_theta(u, &s), 1.0);
    }

    /// The failure this guard exists for, reproduced in four lines: at M = 10 the
    /// pressure is 0.7 % of the total energy, so a slope that perturbs `rho_u` by
    /// 5 % and `rho_e` not at all -- a perfectly bounded slope in each component
    /// separately -- makes the reconstructed pressure negative.
    #[test]
    fn a_componentwise_bounded_slope_can_still_go_negative() {
        let eos = IdealGas::air();
        let u = hypersonic(10.0);
        let s = ConsVar::new(0.0, 0.10 * u.rho_u, 0.0, 0.0, 0.0);
        let face = scaled(u, &s, 0.5);
        assert!(face.rho > 0.0, "density is untouched");
        assert!(
            eos.pressure(&face) < 0.0,
            "expected the unguarded face state to have p < 0, got {}",
            eos.pressure(&face)
        );

        let theta = admissible_theta(u, &s);
        assert!(theta > 0.0 && theta < 1.0, "theta should be interior, got {theta}");
        // What the guard hands the flux is admissible, on both sides of the cell.
        for f in [0.5 * theta, -0.5 * theta] {
            let g = scaled(u, &s, f);
            assert!(cons_admissible(&g), "guarded face state inadmissible at f = {f}");
            assert!(eos.pressure(&g) > 0.0);
        }
    }

    /// `theta` is the LARGEST admissible scaling, not merely an admissible one:
    /// nudging it up by 1 % leaves the admissible set. This is what makes the
    /// guard a limiter rather than a blanket drop to first order.
    #[test]
    fn theta_is_maximal_to_the_bisection_tolerance() {
        let u = hypersonic(12.0);
        for s in [
            ConsVar::new(0.0, 0.2 * u.rho_u, 0.0, 0.0, 0.0),
            ConsVar::new(0.5 * u.rho, 0.0, 0.0, 0.0, 0.0),
            ConsVar::new(-0.3 * u.rho, 0.4 * u.rho_u, 0.0, 0.0, -0.1 * u.rho_e),
        ] {
            let theta = admissible_theta(u, &s);
            assert!(theta < 1.0, "slope was meant to bite, got theta = {theta}");
            let over = (theta * 1.05).min(1.0);
            let bad = !cons_admissible(&scaled(u, &s, 0.5 * over))
                || !cons_admissible(&scaled(u, &s, -0.5 * over));
            assert!(bad, "theta = {theta} was not maximal: {over} is still admissible");
        }
    }

    /// A zero slope is admissible at theta = 1 trivially, which is the cheap path
    /// the system relies on for the overwhelming majority of cells.
    #[test]
    fn zero_slope_is_free() {
        assert_eq!(admissible_theta(hypersonic(8.0), &ConsVar::ZERO), 1.0);
    }
}
