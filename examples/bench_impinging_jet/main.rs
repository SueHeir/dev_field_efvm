//! `bench_impinging_jet` — axisymmetric (r–z) sonic underexpanded jet impinging
//! normally onto a flat immersed plate (`cfd_ibm::Plane`).
//!
//! Second plume–surface-interaction (PSI) validation rung (lit README rung 1.3,
//! top-10 #7). Turns the validated sonic underexpanded free jet from
//! `bench_underexpanded_jet` onto a normal flat plate placed at `z = z_plate`
//! using `cfd_ibm::Plane` with inviscid slip-wall ghost reflection on
//! `cfd_axisym::AxisymmetricMesh`.
//!
//! This binary outputs **raw measurements only** (JSON) and no pass/fail
//! verdicts; all gates against the digitised primary data from Donaldson &
//! Snedeker (1971) and Lamont & Hunt (1980) are evaluated in `sweep.py`.

use cfd_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricMetrics, AxisymmetricSolverPlugin,
};
use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, PressureOutlet, SlipWall, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_ibm::{GhostCellIbmPluginFor, Plane, PlaneIbmPlugin};
use cfd_solver::{
    IntegratorPlugin, MusclSlopes, SlopeLimiter, SolverConfig, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, MeshScheduleSet,
    StructuredMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};
use serde::Serialize;
use std::path::PathBuf;
use std::time::Instant;

// ─── Physical constants ──────────────────────────────────────────────────────

/// Orifice (sonic throat) diameter, metres. All lengths are normalised by D_eff.
const D_STAR: f64 = 1.0e-3;
/// Plenum stagnation pressure, Pa.
const P0: f64 = 1.0e6;
/// Plenum and ambient stagnation temperature, K.
const T0: f64 = 300.0;
/// Air gas constant, J/(kg K).
const R_GAS: f64 = 287.058;
/// Ratio of specific heats (air).
const GAMMA: f64 = 1.4;
/// Axial thickness of clamped plenum block upstream of z = 0.
const X_PLENUM: f64 = 2.0 * D_STAR;

// ─── Case configuration ──────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
struct Case {
    /// Nozzle exit-to-ambient pressure ratio `p_e / p_a` (Donaldson & Snedeker: 1.42, 3.57).
    pr_exit: f64,
    /// Cells per nozzle exit diameter `D* / h`.
    cells_per_d: usize,
    /// Axial domain end (metres, > 0).
    z_max: f64,
    /// Radial domain extent (metres).
    r_max: f64,
}

impl Case {
    fn new(pr_exit: f64, z_plate_over_d: Option<f64>, cells_per_d: usize) -> Self {
        let h = D_STAR / cells_per_d as f64;
        let (z_max, r_max) = match z_plate_over_d {
            Some(zd) => {
                // 4 solid layers behind z_plate so IBM mask + ghosts have full support.
                let z_plate = zd * D_STAR;
                let z_hi = z_plate + 4.0 * h;
                let r_hi = if zd <= 5.5 { 6.0 * D_STAR } else { 8.0 * D_STAR };
                (z_hi, r_hi)
            }
            None => (6.0 * D_STAR, 4.0 * D_STAR),
        };
        Self {
            pr_exit,
            cells_per_d,
            z_max,
            r_max,
        }
    }

    fn h(&self) -> f64 {
        D_STAR / self.cells_per_d as f64
    }

    fn p_star(&self) -> f64 {
        P0 * (2.0 / (GAMMA + 1.0)).powf(GAMMA / (GAMMA - 1.0))
    }

    fn t_star(&self) -> f64 {
        T0 * 2.0 / (GAMMA + 1.0)
    }

    fn a_star(&self) -> f64 {
        (GAMMA * R_GAS * self.t_star()).sqrt()
    }

    fn p_ambient(&self) -> f64 {
        self.p_star() / self.pr_exit
    }

    fn pr_total(&self) -> f64 {
        P0 / self.p_ambient()
    }

    fn throat_prim(&self) -> PrimVar {
        let p = self.p_star();
        let t = self.t_star();
        let rho = p / (R_GAS * t);
        let u = self.a_star();
        PrimVar::new(rho, u, 0.0, 0.0, p, t)
    }

    fn ambient_prim(&self) -> PrimVar {
        let p = self.p_ambient();
        let rho = p / (R_GAS * T0);
        PrimVar::new(rho, 0.0, 0.0, 0.0, p, T0)
    }

    /// Lamont & Hunt (1980) Eq. (2) theoretical normal-force coefficient for a
    /// perpendicular plate (theta = 90 deg) and uniform sonic nozzle (M_N = 1).
    fn cf_theory(&self) -> f64 {
        let pn_over_p0 = self.p_star() / P0;
        pn_over_p0 * (1.0 - 1.0 / self.pr_exit + GAMMA)
    }
}

// ─── Clamped sonic nozzle plenum (z < 0) ─────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Debug)]
enum PlenumZone {
    Orifice,
    Face,
    Flow,
}

#[inline]
fn plenum_zone_rz(p: Vec3) -> PlenumZone {
    if p[0] >= 0.0 {
        return PlenumZone::Flow;
    }
    if p[1] < 0.5 * D_STAR {
        PlenumZone::Orifice
    } else {
        PlenumZone::Face
    }
}

struct Plenum {
    throat: ConsVar,
    ambient: ConsVar,
}

fn plenum_system(
    mesh: Res<AxisymmetricMesh>,
    reg: Res<FieldRegistry>,
    plenum: Res<Plenum>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.physical_point(mesh.cell_centroid(c));
        match plenum_zone_rz(p) {
            PlenumZone::Orifice => state.u[c] = plenum.throat,
            PlenumZone::Face => state.u[c] = plenum.ambient,
            PlenumZone::Flow => {}
        }
    }
}

// ─── Positivity-admissible slope guard + solid-cell slope zeroing ────────────

#[derive(Debug, Clone, Copy, Serialize)]
struct SlopeGuardStats {
    calls: u64,
    axes_limited: u64,
    axes_zeroed: u64,
    min_theta: f64,
    min_rho: f64,
    min_p: f64,
    worst_bad_cells: u64,
    first_bad_call: i64,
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

fn admissible_theta(u: ConsVar, s: &ConsVar) -> f64 {
    let ok = |t: f64| {
        cons_admissible(&scaled(u, s, 0.5 * t)) && cons_admissible(&scaled(u, s, -0.5 * t))
    };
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

fn slope_positivity_guard_system(
    mesh: Res<AxisymmetricMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    mut slopes: ResMut<MusclSlopes>,
    mut stats: ResMut<SlopeGuardStats>,
) {
    let n = mesh.n_cells_total();
    assert_eq!(
        slopes.0.len(),
        n,
        "slope_positivity_guard_system ran before compute_slopes_system"
    );
    let eos: &dyn Eos = &*eos.0;
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask_opt = reg.get::<SolidMask>();

    stats.calls += 1;
    let mut bad = 0u64;
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            continue;
        }
        // Zero slopes inside solid cells so buried stagnant cells never pollute
        // the IBM ghost-cell face reconstruction.
        if let Some(ref mask) = mask_opt {
            if mask.solid[c] {
                slopes.0[c] = [ConsVar::ZERO; 3];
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
                }
                slopes.0[c][axis] = ConsVar::new(
                    theta * s.rho,
                    theta * s.rho_u,
                    theta * s.rho_v,
                    theta * s.rho_w,
                    theta * s.rho_e,
                );
            }
        }
    }
    if bad > 0 {
        if stats.first_bad_call < 0 {
            stats.first_bad_call = stats.calls as i64;
        }
        stats.worst_bad_cells = stats.worst_bad_cells.max(bad);
    }
}

// ─── Diagnostics ─────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, Serialize)]
struct RadialPoint {
    r_over_d: f64,
    p_over_p0: f64,
    p_over_p_stag: f64,
    p_norm_gauge: f64,
    u_r: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct AxisPoint {
    z_over_d: f64,
    mach: f64,
    p_over_p0: f64,
    rho: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct HistoryPoint {
    step: usize,
    crossings: f64,
    p_stag_over_p0: f64,
    c_f: f64,
    z_shock_over_d: Option<f64>,
}

#[derive(Debug, Serialize)]
struct RunRecord {
    case_id: String,
    mode: String,
    host: String,
    arch: String,
    limiter: String,
    pr_exit: f64,
    pr_total: f64,
    pa_over_p0: f64,
    z_plate_over_d: Option<f64>,
    cells_per_d: usize,
    nx: usize,
    ny: usize,
    d_eff_over_d: f64,
    steps: usize,
    sim_time: f64,
    crossings: f64,
    wall_secs: f64,
    max_secs: f64,
    converged: bool,
    hit_wall_cap: bool,
    positivity: SlopeGuardStats,
    // Impinging-jet plate observables (time-averaged over crossings >= 3.0; None in free-jet mode)
    p_stag_over_p0: Option<f64>,
    p_stag_std_over_p0: Option<f64>,
    z_shock_over_d: Option<f64>,
    z_first_shock_over_d: Option<f64>,
    standoff_over_d: Option<f64>,
    c_f: Option<f64>,
    c_f_std: Option<f64>,
    c_f_theory: f64,
    avg_samples: usize,
    // Stagnation-bubble observables (recorded only, never gated)
    p_max_over_p_stag: Option<f64>,
    r_pmax_over_d: Option<f64>,
    has_inward_flow: Option<bool>,
    stagnation_bubble_detected: Option<bool>,
    // Free-jet Mach disk (in free-jet mode)
    xm_over_d: Option<f64>,
    history: Vec<HistoryPoint>,
    radial_profile: Vec<RadialPoint>,
    centreline: Vec<AxisPoint>,
}

fn effective_orifice_diameter_rz(mesh: &AxisymmetricMesh) -> f64 {
    let [_, ny, _] = mesh.dims();
    let dr = mesh.spacing(1, 0);
    let mut n_orif = 0usize;
    for j in 0..ny {
        let c = mesh.idx(0, j, 0);
        let r = mesh.cell_radius(c);
        if r < 0.5 * D_STAR {
            n_orif += 1;
        }
    }
    2.0 * (n_orif as f64 * dr)
}

fn extract_centreline(
    mesh: &AxisymmetricMesh,
    state: &CfdState,
    mask_opt: Option<&SolidMask>,
    eos: &IdealGas,
    d_eff: f64,
) -> Vec<AxisPoint> {
    let [nx, _, _] = mesh.dims();
    let mut out = Vec::new();
    for i in 0..nx {
        let c = mesh.idx(i, 0, 0);
        if let Some(mask) = mask_opt {
            if mask.solid[c] {
                break;
            }
        }
        let z = mesh.physical_point(mesh.cell_centroid(c))[0];
        if z <= 0.0 {
            continue;
        }
        let prim = eos.cons_to_prim(&state.u[c]);
        let a = eos.sound_speed(&state.u[c]);
        let speed = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
        let mach = if a.is_finite() && a > 0.0 { speed / a } else { f64::NAN };
        out.push(AxisPoint {
            z_over_d: z / d_eff,
            mach,
            p_over_p0: prim.p / P0,
            rho: prim.rho,
        });
    }
    out
}

/// Parabolic sub-cell refinement of the steepest negative dM/dz at index `k`.
fn refine_shock_location(pts: &[AxisPoint], k: usize) -> f64 {
    if k == 0 || k + 1 >= pts.len() {
        return pts[k].z_over_d;
    }
    let dm = |idx: usize| -> f64 {
        let dz = pts[idx + 1].z_over_d - pts[idx - 1].z_over_d;
        (pts[idx + 1].mach - pts[idx - 1].mach) / dz
    };
    if k < 2 || k + 2 >= pts.len() {
        return pts[k].z_over_d;
    }
    let y0 = dm(k - 1);
    let y1 = dm(k);
    let y2 = dm(k + 1);
    let denom = y0 - 2.0 * y1 + y2;
    let delta = if denom.abs() > 1e-12 {
        (0.5 * (y0 - y2) / denom).clamp(-0.5, 0.5)
    } else {
        0.0
    };
    let dz = 0.5 * (pts[k + 1].z_over_d - pts[k - 1].z_over_d);
    pts[k].z_over_d + delta * dz
}

/// Locate (first_shock, plate_shock) on the centreline.
/// - `first_shock`: steepest negative dM/dz after the first Mach peak (`M > 1.15`).
/// - `plate_shock`: steepest negative dM/dz in the final compression approaching
///   the plate (the last local steepest negative dM/dz where M drops across ~1.0).
fn locate_shocks(pts: &[AxisPoint]) -> (Option<f64>, Option<f64>) {
    if pts.len() < 6 {
        return (None, None);
    }
    // Find first supersonic peak (M > 1.15)
    let mut first_peak = None;
    for k in 1..pts.len() - 1 {
        if pts[k].mach > 1.15 && pts[k].mach >= pts[k - 1].mach && pts[k].mach >= pts[k + 1].mach {
            first_peak = Some(k);
            break;
        }
    }
    let first_shock = first_peak.and_then(|pk| {
        // Steepest negative dM/dz between pk and the first local minimum after pk
        let mut best_k = None;
        let mut best_slope = 0.0f64;
        for k in (pk + 1)..(pts.len() - 1) {
            let slope = (pts[k + 1].mach - pts[k - 1].mach)
                / (pts[k + 1].z_over_d - pts[k - 1].z_over_d);
            if slope < best_slope {
                best_slope = slope;
                best_k = Some(k);
            }
            // Stop after passing the first minimum where M starts rising again
            if best_k.is_some() && pts[k + 1].mach > pts[k].mach + 0.02 && pts[k].mach < pts[pk].mach - 0.1 {
                break;
            }
        }
        best_k.map(|k| refine_shock_location(pts, k))
    });

    // Plate shock: scan backward from the plate to find the last crossing from
    // M > 1.05 down toward subsonic stagnation at the plate.
    let mut last_supersonic = None;
    for k in (1..pts.len() - 1).rev() {
        if pts[k].mach > 1.05 {
            last_supersonic = Some(k);
            break;
        }
    }
    let plate_shock = last_supersonic.and_then(|k_sup| {
        // Search from the local Mach peak preceding k_sup to the plate for the
        // steepest negative dM/dz.
        let mut k_start = k_sup;
        while k_start > 1 && pts[k_start - 1].mach >= pts[k_start].mach {
            k_start -= 1;
        }
        let mut best_k = None;
        let mut best_slope = 0.0f64;
        for k in (k_start.max(1))..(pts.len() - 1) {
            let slope = (pts[k + 1].mach - pts[k - 1].mach)
                / (pts[k + 1].z_over_d - pts[k - 1].z_over_d);
            if slope < best_slope {
                best_slope = slope;
                best_k = Some(k);
            }
        }
        best_k.map(|k| refine_shock_location(pts, k))
    });

    (first_shock, plate_shock)
}

/// Extract plate radial pressure profile and integrated normal force coefficient `C_F`.
fn extract_plate_diagnostics(
    mesh: &AxisymmetricMesh,
    state: &CfdState,
    mask: &SolidMask,
    eos: &IdealGas,
    case: &Case,
    d_eff: f64,
) -> (f64, f64, Vec<RadialPoint>, f64, f64, bool, bool) {
    let [nx, ny, _] = mesh.dims();
    // Locate the last fluid column i_wall immediately upstream of the solid plate.
    let mut i_wall = 0usize;
    for i in 0..nx - 1 {
        if !mask.solid[mesh.idx(i, 0, 0)] && mask.solid[mesh.idx(i + 1, 0, 0)] {
            i_wall = i;
            break;
        }
    }

    let p_a = case.p_ambient();
    let p_stag = eos.pressure(&state.u[mesh.idx(i_wall, 0, 0)]);
    let denom = (p_stag - p_a).max(1.0);
    let dr = mesh.spacing(1, 0);

    let mut force_p = 0.0f64;
    let mut profile = Vec::with_capacity(ny);
    let mut p_max = p_stag;
    let mut r_pmax = 0.0f64;
    let mut has_inward_flow = false;

    for j in 0..ny {
        let c = mesh.idx(i_wall, j, 0);
        let r = mesh.cell_radius(c);
        let prim = eos.cons_to_prim(&state.u[c]);
        let r_over_d = r / d_eff;
        // Axisymmetric ring area: 2 pi r dr
        force_p += (prim.p - p_a) * std::f64::consts::TAU * r * dr;
        if prim.p > p_max {
            p_max = prim.p;
            r_pmax = r_over_d;
        }
        if r_over_d < 1.5 && prim.v < -1.0 {
            has_inward_flow = true;
        }
        profile.push(RadialPoint {
            r_over_d,
            p_over_p0: prim.p / P0,
            p_over_p_stag: prim.p / p_stag,
            p_norm_gauge: (prim.p - p_a) / denom,
            u_r: prim.v,
        });
    }

    let a_n = std::f64::consts::FRAC_PI_4 * d_eff * d_eff;
    let c_f = force_p / (P0 * a_n);
    let p_max_over_p_stag = p_max / p_stag;
    let bubble = p_max_over_p_stag > 1.02 && r_pmax > 0.15;

    (
        p_stag / P0,
        c_f,
        profile,
        p_max_over_p_stag,
        r_pmax,
        has_inward_flow,
        bubble,
    )
}

// ─── CLI ─────────────────────────────────────────────────────────────────────

fn arg_val(args: &[String], flag: &str) -> Option<String> {
    args.iter()
        .position(|a| a == flag)
        .and_then(|i| args.get(i + 1))
        .cloned()
}

fn has_flag(args: &[String], flag: &str) -> bool {
    args.iter().any(|a| a == flag)
}

fn host_name() -> String {
    std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| {
            std::fs::read_to_string("/etc/hostname")
                .map(|s| s.trim().to_string())
                .unwrap_or_else(|_| "unknown".to_string())
        })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let pr_exit: f64 = arg_val(&args, "--pr-exit")
        .unwrap_or_else(|| "3.57".into())
        .parse()
        .expect("--pr-exit");
    let free_jet = has_flag(&args, "--free-jet");
    let z_plate_over_d: Option<f64> = if free_jet {
        None
    } else {
        Some(
            arg_val(&args, "--z-over-d")
                .unwrap_or_else(|| "1.96".into())
                .parse()
                .expect("--z-over-d"),
        )
    };
    let cells_per_d: usize = arg_val(&args, "--cells-per-d")
        .unwrap_or_else(|| "16".into())
        .parse()
        .expect("--cells-per-d");
    let cfl: f64 = arg_val(&args, "--cfl")
        .unwrap_or_else(|| "0.45".into())
        .parse()
        .expect("--cfl");
    let max_crossings: f64 = arg_val(&args, "--max-crossings")
        .unwrap_or_else(|| "10.0".into())
        .parse()
        .expect("--max-crossings");
    let max_secs: f64 = arg_val(&args, "--max-secs")
        .unwrap_or_else(|| "600".into())
        .parse()
        .expect("--max-secs");
    let limiter_str = arg_val(&args, "--limiter").unwrap_or_else(|| "minmod".into());
    let limiter = match limiter_str.as_str() {
        "minmod" => SlopeLimiter::Minmod,
        "mc" => SlopeLimiter::MonotonizedCentral,
        other => panic!("unknown --limiter {other} (expected minmod|mc)"),
    };
    let out_path: Option<PathBuf> = arg_val(&args, "--out").map(PathBuf::from);
    let case_id = arg_val(&args, "--case-id").unwrap_or_else(|| match z_plate_over_d {
        Some(zd) => format!("pr{pr_exit:.2}_z{zd:.2}_n{cells_per_d}"),
        None => format!("pr{pr_exit:.2}_freejet_n{cells_per_d}"),
    });

    let case = Case::new(pr_exit, z_plate_over_d, cells_per_d);
    let h = case.h();
    let nx = ((X_PLENUM + case.z_max) / h).round() as usize;
    let ny = (case.r_max / h).round() as usize;
    let z_hi_exact = -X_PLENUM + nx as f64 * h;
    let r_hi_exact = ny as f64 * h;

    let cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [-X_PLENUM, 0.0, 0.0],
        bounds_hi: [z_hi_exact, r_hi_exact, h],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let eos = IdealGas::air();
    let throat = eos.prim_to_cons(&case.throat_prim());
    let ambient = eos.prim_to_cons(&case.ambient_prim());

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |p| {
            match plenum_zone_rz(p) {
                PlenumZone::Orifice => throat,
                PlenumZone::Face | PlenumZone::Flow => ambient,
            }
        }))
        .add_plugins(cfd_solver::IdealGasPlugin)
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(
            BoundaryRegistry::default()
                .with(BoundarySide::XLo, SupersonicOutflow)
                .with(BoundarySide::XHi, PressureOutlet { p: case.p_ambient() })
                .with(BoundarySide::YLo, AxisSymmetry)
                .with(BoundarySide::YHi, PressureOutlet { p: case.p_ambient() })
                .with(BoundarySide::ZLo, SlipWall)
                .with(BoundarySide::ZHi, SlipWall),
        ));

    // Register IBM BEFORE AxisymFluxPlugin so apply_ibm_ghost_bc runs before
    // compute_slopes_system in MeshScheduleSet::PreFlux.
    if let Some(zd) = z_plate_over_d {
        let z_plate = zd * D_STAR;
        let plate = Plane::new([z_plate, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        app.add_plugins(GhostCellIbmPluginFor::<AxisymmetricMesh>::new().with_slip())
            .add_plugins(PlaneIbmPlugin::<AxisymmetricMesh>::new(plate, ambient));
    }

    app.add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc().with_muscl(limiter))
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(
            SolverConfig {
                cfl,
                fixed_dt: None,
                viscous: false,
            },
        ));

    app.add_resource(Plenum { throat, ambient });
    app.add_resource(SlopeGuardStats::default());
    // Positivity-admissible slope guard runs right after compute_slopes_system
    // in PreFlux (registration order).
    app.add_update_system(slope_positivity_guard_system, MeshScheduleSet::PreFlux);
    app.add_update_system(plenum_system, MeshScheduleSet::PostUpdate);
    app.prepare();

    let d_eff = {
        let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
        effective_orifice_diameter_rz(&mesh)
    };
    let t_cross = match z_plate_over_d {
        Some(zd) => (zd * D_STAR + case.r_max) / case.a_star(),
        None => case.z_max / case.a_star(),
    };

    let t0_wall = Instant::now();
    let mut step = 0usize;
    let mut converged = false;
    let mut hit_wall_cap = false;
    let mut stable_streak = 0usize;
    let mut prev_p_stag: Option<f64> = None;
    let mut prev_cf: Option<f64> = None;
    let mut prev_xm: Option<f64> = None;
    let mut history = Vec::new();

    // Time-averaging accumulators for crossings >= 3.0 (removes acoustic
    // impingement-tone oscillations, matching time-averaged pressure taps and
    // steady momentum balance).
    let mut avg_samples = 0usize;
    let mut sum_plate_p: Vec<f64> = Vec::new();
    let mut sum_plate_ur: Vec<f64> = Vec::new();
    let mut sum_cl_mach: Vec<f64> = Vec::new();
    let mut sum_cl_p: Vec<f64> = Vec::new();
    let mut sum_cl_rho: Vec<f64> = Vec::new();
    let mut p_stag_series: Vec<f64> = Vec::new();
    let mut cf_series: Vec<f64> = Vec::new();

    loop {
        app.run();
        step += 1;

        let sim_time = app.get_resource_ref::<SolverState>().unwrap().time;
        let crossings = sim_time / t_cross;
        let wall_secs = t0_wall.elapsed().as_secs_f64();

        // Accumulate time-average every 10 steps once crossings >= 3.0.
        if crossings >= 3.0 && step.is_multiple_of(10) {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let mask_opt = reg.get::<SolidMask>();
            let cl = extract_centreline(&mesh, &state, mask_opt.as_deref(), &eos, d_eff);
            if sum_cl_mach.is_empty() {
                sum_cl_mach.resize(cl.len(), 0.0);
                sum_cl_p.resize(cl.len(), 0.0);
                sum_cl_rho.resize(cl.len(), 0.0);
            }
            for (k, pt) in cl.iter().enumerate() {
                sum_cl_mach[k] += pt.mach;
                sum_cl_p[k] += pt.p_over_p0;
                sum_cl_rho[k] += pt.rho;
            }
            if let Some(ref mask) = mask_opt {
                let (ps, cf, prof, _, _, _, _) =
                    extract_plate_diagnostics(&mesh, &state, mask, &eos, &case, d_eff);
                if sum_plate_p.is_empty() {
                    sum_plate_p.resize(prof.len(), 0.0);
                    sum_plate_ur.resize(prof.len(), 0.0);
                }
                for (j, pt) in prof.iter().enumerate() {
                    sum_plate_p[j] += pt.p_over_p0 * P0;
                    sum_plate_ur[j] += pt.u_r;
                }
                p_stag_series.push(ps);
                cf_series.push(cf);
            }
            avg_samples += 1;
        }

        if step.is_multiple_of(100) || crossings >= max_crossings || wall_secs >= max_secs {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let mask_opt = reg.get::<SolidMask>();
            let cl = extract_centreline(&mesh, &state, mask_opt.as_deref(), &eos, d_eff);
            let (first_s, plate_s) = locate_shocks(&cl);

            if let Some(ref mask) = mask_opt {
                let (p_stag_p0, c_f, _, _, _, _, _) =
                    extract_plate_diagnostics(&mesh, &state, mask, &eos, &case, d_eff);
                history.push(HistoryPoint {
                    step,
                    crossings,
                    p_stag_over_p0: p_stag_p0,
                    c_f,
                    z_shock_over_d: plate_s,
                });
                if crossings >= 2.0 {
                    if let (Some(pp), Some(pc)) = (prev_p_stag, prev_cf) {
                        let dp = (p_stag_p0 - pp).abs() / pp.abs().max(1e-9);
                        let dc = (c_f - pc).abs() / pc.abs().max(1e-9);
                        if dp < 2e-3 && dc < 2e-3 {
                            stable_streak += 1;
                        } else {
                            stable_streak = 0;
                        }
                    }
                }
                prev_p_stag = Some(p_stag_p0);
                prev_cf = Some(c_f);
                if stable_streak >= 5 && crossings >= 4.0 {
                    converged = true;
                    break;
                }
            } else {
                history.push(HistoryPoint {
                    step,
                    crossings,
                    p_stag_over_p0: f64::NAN,
                    c_f: f64::NAN,
                    z_shock_over_d: first_s,
                });
                if crossings >= 2.0 {
                    if let (Some(xm_now), Some(xm_old)) = (first_s, prev_xm) {
                        if (xm_now - xm_old).abs() / xm_old.abs().max(1e-9) < 2e-3 {
                            stable_streak += 1;
                        } else {
                            stable_streak = 0;
                        }
                    }
                }
                prev_xm = first_s;
                if stable_streak >= 5 && crossings >= 4.0 {
                    converged = true;
                    break;
                }
            }

            if crossings >= max_crossings {
                break;
            }
            if wall_secs >= max_secs {
                hit_wall_cap = true;
                break;
            }
        }
    }

    let wall_secs = t0_wall.elapsed().as_secs_f64();
    let sim_time = app.get_resource_ref::<SolverState>().unwrap().time;
    let crossings = sim_time / t_cross;
    let positivity = *app.get_resource_ref::<SlopeGuardStats>().unwrap();

    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask_opt = reg.get::<SolidMask>();
    let mut cl = extract_centreline(&mesh, &state, mask_opt.as_deref(), &eos, d_eff);
    if avg_samples > 0 && sum_cl_mach.len() == cl.len() {
        let inv = 1.0 / avg_samples as f64;
        for (k, pt) in cl.iter_mut().enumerate() {
            pt.mach = sum_cl_mach[k] * inv;
            pt.p_over_p0 = sum_cl_p[k] * inv;
            pt.rho = sum_cl_rho[k] * inv;
        }
    }
    let (first_s, plate_s) = locate_shocks(&cl);

    let std_dev = |xs: &[f64]| -> Option<f64> {
        if xs.len() < 2 {
            return None;
        }
        let m = xs.iter().sum::<f64>() / xs.len() as f64;
        let v = xs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / xs.len() as f64;
        Some(v.sqrt())
    };

    let (
        p_stag_over_p0,
        p_stag_std_over_p0,
        z_shock_over_d,
        z_first_shock_over_d,
        standoff_over_d,
        c_f,
        c_f_std,
        p_max_over_p_stag,
        r_pmax_over_d,
        has_inward_flow,
        stagnation_bubble_detected,
        xm_over_d,
        radial_profile,
    ) = if let (Some(zd), Some(ref mask)) = (z_plate_over_d, mask_opt) {
        let (ps_inst, cf_inst, mut prof, pm_i, rpm_i, inw_i, bub_i) =
            extract_plate_diagnostics(&mesh, &state, mask, &eos, &case, d_eff);
        let (ps, cf, pm, rpm, inw, bub) = if avg_samples > 0 && sum_plate_p.len() == prof.len() {
            let inv = 1.0 / avg_samples as f64;
            let p_a = case.p_ambient();
            let dr = mesh.spacing(1, 0);
            let p_stag = sum_plate_p[0] * inv;
            let denom = (p_stag - p_a).max(1.0);
            let mut force_p = 0.0f64;
            let mut p_max = p_stag;
            let mut r_pmax = 0.0f64;
            let mut has_inw = false;
            for (j, pt) in prof.iter_mut().enumerate() {
                let p_avg = sum_plate_p[j] * inv;
                let ur_avg = sum_plate_ur[j] * inv;
                let r = pt.r_over_d * d_eff;
                force_p += (p_avg - p_a) * std::f64::consts::TAU * r * dr;
                if p_avg > p_max {
                    p_max = p_avg;
                    r_pmax = pt.r_over_d;
                }
                if pt.r_over_d < 1.5 && ur_avg < -1.0 {
                    has_inw = true;
                }
                pt.p_over_p0 = p_avg / P0;
                pt.p_over_p_stag = p_avg / p_stag;
                pt.p_norm_gauge = (p_avg - p_a) / denom;
                pt.u_r = ur_avg;
            }
            let a_n = std::f64::consts::FRAC_PI_4 * d_eff * d_eff;
            let cf_avg = force_p / (P0 * a_n);
            let pm_ratio = p_max / p_stag;
            let bubble = pm_ratio > 1.02 && r_pmax > 0.15;
            (p_stag / P0, cf_avg, pm_ratio, r_pmax, has_inw, bubble)
        } else {
            (ps_inst, cf_inst, pm_i, rpm_i, inw_i, bub_i)
        };
        let standoff = plate_s.map(|zs| zd - zs);
        (
            Some(ps),
            std_dev(&p_stag_series),
            plate_s,
            first_s,
            standoff,
            Some(cf),
            std_dev(&cf_series),
            Some(pm),
            Some(rpm),
            Some(inw),
            Some(bub),
            None,
            prof,
        )
    } else {
        (
            None,
            None,
            None,
            first_s,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            first_s,
            Vec::new(),
        )
    };

    let rec = RunRecord {
        case_id: case_id.clone(),
        mode: if free_jet { "free_jet".into() } else { "impinging_plate".into() },
        host: host_name(),
        arch: std::env::consts::ARCH.to_string(),
        limiter: limiter_str,
        pr_exit,
        pr_total: case.pr_total(),
        pa_over_p0: case.p_ambient() / P0,
        z_plate_over_d,
        cells_per_d,
        nx,
        ny,
        d_eff_over_d: d_eff / D_STAR,
        steps: step,
        sim_time,
        crossings,
        wall_secs,
        max_secs,
        converged,
        hit_wall_cap,
        positivity,
        p_stag_over_p0,
        p_stag_std_over_p0,
        z_shock_over_d,
        z_first_shock_over_d,
        standoff_over_d,
        c_f,
        c_f_std,
        c_f_theory: case.cf_theory(),
        avg_samples,
        p_max_over_p_stag,
        r_pmax_over_d,
        has_inward_flow,
        stagnation_bubble_detected,
        xm_over_d,
        history,
        radial_profile,
        centreline: cl,
    };

    let json = serde_json::to_string_pretty(&rec).expect("serialize RunRecord");
    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).expect("create output dir");
        }
        std::fs::write(&path, &json).expect("write JSON");
        eprintln!(
            "[{case_id}] wrote {} | steps={step} cross={crossings:.2} wall={wall_secs:.1}s conv={converged} p_stag/p0={p_stag_over_p0:?} c_f={c_f:?} (th={:.4}) z_shock={z_shock_over_d:?} standoff={standoff_over_d:?} xm={xm_over_d:?}",
            path.display(),
            case.cf_theory(),
        );
    } else {
        println!("{json}");
    }
}
