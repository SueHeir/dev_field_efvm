//! `bench_rodrigues2024_mars_plate` — axisymmetric (r–z) supersonic underexpanded
//! N₂ jet impinging on a flat plate at Martian-relevant ambient pressure
//! (~600–640 Pa), validating against NASA PSI ground test data of
//! Rodrigues et al. (2024), NASA NTRS 20240007236 (Table 1, Figs. 3–5).
//!
//! Nozzle exit (`A/A* = 31.7`, `De = 1.38 cm`, isentropic `Me ≈ 5.302`,
//! `T0 ≈ 501–505 K`, `P0 ≈ 9.64–9.68e5 Pa`, `ṁ ≈ 8.1 g/s`) is modelled as a
//! **uniform supersonic inflow** at `z = 0, r < De/2`. The overexpanded
//! `0.32 g/s` condition from Table 1 shows significant nozzle-exit flow
//! separation in the PLIF images (Figs. 6–7) and is explicitly out of scope.
//!
//! This binary outputs **raw measurements only** (JSON, plus optional 2-D field
//! dumps for shock-structure visualisation) and no pass/fail verdicts; all gates
//! against the digitised Fig. 5 data are evaluated in `sweep.py`.

use cfd_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricMetrics, AxisymmetricSolverPlugin,
};
use cfd_boundary::{BoundaryCondition, BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    IntegratorPlugin, MusclSlopes, SlopeLimiter, SolverConfig, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, MeshScheduleSet,
    StructuredMesh, UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};
use serde::Serialize;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

// ─── Physical constants (Rodrigues et al. 2024, Sec. II & Table 1) ───────────

/// Nozzle exit diameter De = 1.38 cm = 0.0138 m.
const DE: f64 = 0.0138;
/// Nozzle area ratio A / A* = 31.7.
const AREA_RATIO: f64 = 31.7;
/// Specific heat ratio of N₂ (calorically perfect at T <= 505 K).
const GAMMA: f64 = 1.4;
/// Specific gas constant of N₂: R_u / M_N2 = 8314.462618 / 28.0134 [J/(kg K)].
const R_N2: f64 = 296.803;
/// Ambient vacuum-chamber gas temperature (unheated 20-ft chamber), K.
const T_AMBIENT: f64 = 300.0;
/// Target radial station for Fig. 5 comparison: x'/De = 1.4.
const X_PRIME_TARGET: f64 = 1.4;

/// Table 1 (p. 3) underexpanded test conditions (`ṁ = 8.1 g/s`).
#[derive(Clone, Copy, Debug)]
struct Table1Row {
    h_over_de: usize,
    p0_pa: f64,
    t0_k: f64,
    pa_lo_pa: f64,
    pa_hi_pa: f64,
}

const TABLE1_UNDEREXPANDED: [Table1Row; 6] = [
    Table1Row { h_over_de: 10, p0_pa: 9.68e5, t0_k: 504.0, pa_lo_pa: 605.0, pa_hi_pa: 641.0 },
    Table1Row { h_over_de: 8,  p0_pa: 9.67e5, t0_k: 504.0, pa_lo_pa: 599.0, pa_hi_pa: 635.0 },
    Table1Row { h_over_de: 5,  p0_pa: 9.64e5, t0_k: 505.0, pa_lo_pa: 598.0, pa_hi_pa: 640.0 },
    Table1Row { h_over_de: 4,  p0_pa: 9.64e5, t0_k: 503.0, pa_lo_pa: 602.0, pa_hi_pa: 638.0 },
    Table1Row { h_over_de: 3,  p0_pa: 9.67e5, t0_k: 501.0, pa_lo_pa: 597.0, pa_hi_pa: 635.0 },
    Table1Row { h_over_de: 2,  p0_pa: 9.65e5, t0_k: 503.0, pa_lo_pa: 601.0, pa_hi_pa: 639.0 },
];

fn table1_row(h_over_de: usize) -> Table1Row {
    TABLE1_UNDEREXPANDED
        .iter()
        .copied()
        .find(|r| r.h_over_de == h_over_de)
        .unwrap_or_else(|| panic!("unsupported h/De={h_over_de} (expected one of 2, 3, 4, 5, 8, 10)"))
}

/// Solve the isentropic area-Mach relation for the supersonic root `M > 1`.
fn solve_isentropic_mach(area_ratio: f64, gamma: f64) -> f64 {
    let area_mach = |m: f64| -> f64 {
        let term = (2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * m * m);
        (1.0 / m) * term.powf((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    };
    let (mut lo, mut hi) = (1.01_f64, 15.0_f64);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if area_mach(mid) < area_ratio {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

// ─── Case configuration ──────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
struct Case {
    row: Table1Row,
    pa_pa: f64,
    me: f64,
    pe_pa: f64,
    te_k: f64,
    rho_e: f64,
    ue_m_s: f64,
    mdot_g_s: f64,
    cells_per_de: usize,
    z_max: f64,
    r_max: f64,
}

impl Case {
    fn new(h_over_de: usize, cells_per_de: usize, pa_override: Option<f64>) -> Self {
        let row = table1_row(h_over_de);
        let pa_pa = pa_override.unwrap_or(0.5 * (row.pa_lo_pa + row.pa_hi_pa));
        let me = solve_isentropic_mach(AREA_RATIO, GAMMA);
        let t_ratio = 1.0 / (1.0 + 0.5 * (GAMMA - 1.0) * me * me);
        let p_ratio = t_ratio.powf(GAMMA / (GAMMA - 1.0));
        let te_k = row.t0_k * t_ratio;
        let pe_pa = row.p0_pa * p_ratio;
        let rho_e = pe_pa / (R_N2 * te_k);
        let ae = (GAMMA * R_N2 * te_k).sqrt();
        let ue_m_s = me * ae;
        let area_e = std::f64::consts::FRAC_PI_4 * DE * DE;
        let mdot_g_s = rho_e * ue_m_s * area_e * 1.0e3;

        let z_max = h_over_de as f64 * DE;
        let r_max = if h_over_de >= 8 { 7.0 * DE } else { 6.0 * DE };

        Self {
            row,
            pa_pa,
            me,
            pe_pa,
            te_k,
            rho_e,
            ue_m_s,
            mdot_g_s,
            cells_per_de,
            z_max,
            r_max,
        }
    }

    fn h_cell(&self) -> f64 {
        DE / self.cells_per_de as f64
    }

    fn exit_prim(&self) -> PrimVar {
        PrimVar::new(self.rho_e, self.ue_m_s, 0.0, 0.0, self.pe_pa, self.te_k)
    }

    fn ambient_prim(&self) -> PrimVar {
        let rho_a = self.pa_pa / (R_N2 * T_AMBIENT);
        PrimVar::new(rho_a, 0.0, 0.0, 0.0, self.pa_pa, T_AMBIENT)
    }

    /// Lamont & Hunt (1980) Eq. (2) momentum-balance normal-force coefficient
    /// for uniform supersonic exit `M_e`: `C_F = (p_e / p_0)(1 - p_a/p_e + gamma M_e^2)`.
    fn cf_theory(&self) -> f64 {
        (self.pe_pa / self.row.p0_pa) * (1.0 - self.pa_pa / self.pe_pa + GAMMA * self.me * self.me)
    }
}

// ─── Characteristic ambient far-field BC (prevents runaway inflow feedback) ──

/// Open quiescent vacuum-chamber boundary condition:
///   - Outflow (`u · n_out > 0`): supersonic -> zero-gradient (`*interior`);
///     subsonic -> extrapolate `(rho, u, v, w)` with `p = p_a`.
///   - Inflow / entrainment (`u · n_out <= 0`): quiescent ambient chamber state
///     `(rho_a, 0, 0, 0, p_a, T_a)`.
struct AmbientFarfield {
    ambient: ConsVar,
    p_a: f64,
}

impl BoundaryCondition for AmbientFarfield {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let mut prim = eos.cons_to_prim(interior);
        let u_out = match side {
            BoundarySide::XLo => -prim.u,
            BoundarySide::XHi => prim.u,
            BoundarySide::YLo => -prim.v,
            BoundarySide::YHi => prim.v,
            BoundarySide::ZLo => -prim.w,
            BoundarySide::ZHi => prim.w,
        };
        if u_out <= 0.0 {
            return self.ambient;
        }
        let a = eos.sound_speed(interior);
        if a.is_finite() && u_out >= a {
            *interior
        } else {
            prim.p = self.p_a;
            prim.t = eos.temperature_from_p_rho(self.p_a, prim.rho);
            eos.prim_to_cons(&prim)
        }
    }

    fn name(&self) -> &'static str {
        "AmbientFarfield"
    }
}

// ─── Uniform supersonic nozzle-exit inflow ghost fill (z < 0, r < De/2) ──────

struct NozzleInflow {
    exit_cons: ConsVar,
    radius: f64,
}

/// Runs in `MeshScheduleSet::Boundary` right after `BoundaryPlugin` so that
/// `XLo` (`z = 0`) acts as:
///   - uniform supersonic inflow (`M_e ≈ 5.302`) for `r < De / 2`, and
///   - `PressureOutlet { p: Pa }` (already filled by `BoundaryPlugin`) for `r >= De / 2`.
fn nozzle_inflow_ghost_system(
    mesh: Res<AxisymmetricMesh>,
    reg: Res<FieldRegistry>,
    inflow: Res<NozzleInflow>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mesh.n_cells_total() {
        if mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.physical_point(mesh.cell_centroid(c));
        if p[0] < 0.0 && p[1] < inflow.radius {
            state.u[c] = inflow.exit_cons;
        }
    }
}

// ─── Positivity-admissible slope guard ───────────────────────────────────────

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
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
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

    stats.calls += 1;
    let mut bad = 0_u64;
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            continue;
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
    r_over_de: f64,
    p_pa: f64,
    u_r_m_s: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct AxisPoint {
    z_over_de: f64,
    mach: f64,
    p_pa: f64,
    rho: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct HistoryPoint {
    step: usize,
    crossings: f64,
    p_1p4_pa: f64,
    p_stag_pa: f64,
    c_f: f64,
    z_shock_over_de: Option<f64>,
}

#[derive(Debug, Serialize)]
struct RunRecord {
    case_id: String,
    host: String,
    arch: String,
    limiter: String,
    h_over_de: usize,
    cells_per_de: usize,
    nx: usize,
    ny: usize,
    de_m: f64,
    de_eff_over_de: f64,
    area_ratio: f64,
    gamma: f64,
    r_gas: f64,
    p0_pa: f64,
    t0_k: f64,
    pa_pa: f64,
    pa_lo_pa: f64,
    pa_hi_pa: f64,
    me_isentropic: f64,
    pe_pa: f64,
    te_k: f64,
    ue_m_s: f64,
    mdot_g_s: f64,
    pe_over_pa: f64,
    steps: usize,
    sim_time: f64,
    crossings: f64,
    wall_secs: f64,
    max_secs: f64,
    converged: bool,
    hit_wall_cap: bool,
    avg_samples: usize,
    positivity: SlopeGuardStats,
    // Primary observables (time-averaged over crossings >= 3.0)
    p_plate_at_1p4_pa: f64,
    p_plate_at_1p4_std_pa: Option<f64>,
    p_stag_pa: f64,
    p_stag_std_pa: Option<f64>,
    p_max_pa: f64,
    r_pmax_over_de: f64,
    p_min_pa: f64,
    r_pmin_over_de: f64,
    has_suction_region: bool,
    double_peaked: bool,
    c_f: f64,
    c_f_std: Option<f64>,
    c_f_theory: f64,
    // Centreline shock locations
    z_first_shock_over_de: Option<f64>,
    z_plate_shock_over_de: Option<f64>,
    standoff_over_de: Option<f64>,
    history: Vec<HistoryPoint>,
    radial_profile: Vec<RadialPoint>,
    centreline: Vec<AxisPoint>,
}

#[derive(Debug, Serialize)]
struct FieldSnapshot {
    case_id: String,
    h_over_de: usize,
    cells_per_de: usize,
    nx: usize,
    ny: usize,
    z_over_de: Vec<f64>,
    r_over_de: Vec<f64>,
    /// Row-major `[i * ny + j]` arrays (time-averaged if `avg_samples > 0`).
    rho: Vec<f64>,
    mach: Vec<f64>,
    p_pa: Vec<f64>,
}

fn effective_nozzle_diameter_rz(mesh: &AxisymmetricMesh) -> f64 {
    let [_, ny, _] = mesh.dims();
    let dr = mesh.spacing(1, 0);
    let mut n_orif = 0_usize;
    for j in 0..ny {
        let c = mesh.idx(0, j, 0);
        let r = mesh.cell_radius(c);
        if r < 0.5 * DE {
            n_orif += 1;
        }
    }
    2.0 * (n_orif as f64 * dr)
}

fn interpolate_radial_pressure(prof: &[RadialPoint], target_r_over_de: f64) -> f64 {
    if prof.is_empty() {
        return f64::NAN;
    }
    if target_r_over_de <= prof[0].r_over_de {
        return prof[0].p_pa;
    }
    for w in prof.windows(2) {
        if target_r_over_de >= w[0].r_over_de && target_r_over_de <= w[1].r_over_de {
            let t = (target_r_over_de - w[0].r_over_de) / (w[1].r_over_de - w[0].r_over_de);
            return w[0].p_pa + t * (w[1].p_pa - w[0].p_pa);
        }
    }
    prof.last().unwrap().p_pa
}

fn extract_centreline(
    mesh: &AxisymmetricMesh,
    state: &CfdState,
    eos: &IdealGas,
    d_eff: f64,
) -> Vec<AxisPoint> {
    let [nx, _, _] = mesh.dims();
    let mut out = Vec::with_capacity(nx);
    for i in 0..nx {
        let c = mesh.idx(i, 0, 0);
        let z = mesh.physical_point(mesh.cell_centroid(c))[0];
        let prim = eos.cons_to_prim(&state.u[c]);
        let a = eos.sound_speed(&state.u[c]);
        let speed = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
        let mach = if a.is_finite() && a > 0.0 { speed / a } else { f64::NAN };
        out.push(AxisPoint {
            z_over_de: z / d_eff,
            mach,
            p_pa: prim.p,
            rho: prim.rho,
        });
    }
    out
}

fn refine_shock_location(pts: &[AxisPoint], k: usize) -> f64 {
    if k < 2 || k + 2 >= pts.len() {
        return pts[k].z_over_de;
    }
    let dm = |idx: usize| -> f64 {
        let dz = pts[idx + 1].z_over_de - pts[idx - 1].z_over_de;
        (pts[idx + 1].mach - pts[idx - 1].mach) / dz
    };
    let y0 = dm(k - 1);
    let y1 = dm(k);
    let y2 = dm(k + 1);
    let denom = y0 - 2.0 * y1 + y2;
    let delta = if denom.abs() > 1e-12 {
        (0.5 * (y0 - y2) / denom).clamp(-0.5, 0.5)
    } else {
        0.0
    };
    let dz = 0.5 * (pts[k + 1].z_over_de - pts[k - 1].z_over_de);
    pts[k].z_over_de + delta * dz
}

fn locate_shocks(pts: &[AxisPoint]) -> (Option<f64>, Option<f64>) {
    if pts.len() < 6 {
        return (None, None);
    }
    // First shock: steepest negative dM/dz after Mach drops below 0.9 * max_mach
    let mut pk = 0_usize;
    for k in 1..pts.len() - 1 {
        if pts[k].mach > pts[pk].mach {
            pk = k;
        }
        if k > 2 && pts[k].mach < pts[pk].mach - 0.5 {
            break;
        }
    }
    let first_shock = {
        let mut best_k = None;
        let mut best_slope = 0.0_f64;
        for k in (pk + 1)..(pts.len() - 1) {
            let slope = (pts[k + 1].mach - pts[k - 1].mach)
                / (pts[k + 1].z_over_de - pts[k - 1].z_over_de);
            if slope < best_slope {
                best_slope = slope;
                best_k = Some(k);
            }
            if best_k.is_some()
                && pts[k + 1].mach > pts[k].mach + 0.05
                && pts[k].mach < pts[pk].mach - 0.5
            {
                break;
            }
        }
        best_k.map(|k| refine_shock_location(pts, k))
    };

    // Plate shock: scan backward from the plate for the last supersonic point
    let mut last_sup = None;
    for k in (1..pts.len() - 1).rev() {
        if pts[k].mach > 1.05 {
            last_sup = Some(k);
            break;
        }
    }
    let plate_shock = last_sup.and_then(|k_sup| {
        let mut k_start = k_sup;
        while k_start > 1 && pts[k_start - 1].mach >= pts[k_start].mach {
            k_start -= 1;
        }
        let mut best_k = None;
        let mut best_slope = 0.0_f64;
        for k in (k_start.max(1))..(pts.len() - 1) {
            let slope = (pts[k + 1].mach - pts[k - 1].mach)
                / (pts[k + 1].z_over_de - pts[k - 1].z_over_de);
            if slope < best_slope {
                best_slope = slope;
                best_k = Some(k);
            }
        }
        best_k.map(|k| refine_shock_location(pts, k))
    });

    (first_shock, plate_shock)
}

fn extract_plate_profile(
    mesh: &AxisymmetricMesh,
    state: &CfdState,
    eos: &IdealGas,
    case: &Case,
    d_eff: f64,
) -> (f64, f64, f64, Vec<RadialPoint>) {
    let [nx, ny, _] = mesh.dims();
    let i_wall = nx - 1;
    let dr = mesh.spacing(1, 0);
    let mut force_p = 0.0_f64;
    let mut profile = Vec::with_capacity(ny);

    for j in 0..ny {
        let c = mesh.idx(i_wall, j, 0);
        let r = mesh.cell_radius(c);
        let prim = eos.cons_to_prim(&state.u[c]);
        force_p += (prim.p - case.pa_pa) * std::f64::consts::TAU * r * dr;
        profile.push(RadialPoint {
            r_over_de: r / d_eff,
            p_pa: prim.p,
            u_r_m_s: prim.v,
        });
    }

    let p_stag = profile[0].p_pa;
    let p_1p4 = interpolate_radial_pressure(&profile, X_PRIME_TARGET);
    let a_e = std::f64::consts::FRAC_PI_4 * d_eff * d_eff;
    let c_f = force_p / (case.row.p0_pa * a_e);
    (p_stag, p_1p4, c_f, profile)
}

// ─── CLI ─────────────────────────────────────────────────────────────────────

fn arg_val(args: &[String], flag: &str) -> Option<String> {
    args.iter()
        .position(|a| a == flag)
        .and_then(|i| args.get(i + 1))
        .cloned()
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
    let h_over_de: usize = arg_val(&args, "--h-over-de")
        .unwrap_or_else(|| "8".into())
        .parse()
        .expect("--h-over-de");
    let cells_per_de: usize = arg_val(&args, "--cells-per-de")
        .unwrap_or_else(|| "16".into())
        .parse()
        .expect("--cells-per-de");
    let pa_override: Option<f64> = arg_val(&args, "--pa").map(|s| s.parse().expect("--pa"));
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
    let field_out_path: Option<PathBuf> = arg_val(&args, "--dump-field").map(PathBuf::from);
    let case_id = arg_val(&args, "--case-id")
        .unwrap_or_else(|| format!("h{h_over_de:02}_n{cells_per_de}_{limiter_str}"));

    let case = Case::new(h_over_de, cells_per_de, pa_override);
    let h = case.h_cell();
    let nx = (case.z_max / h).round() as usize;
    let ny = (case.r_max / h).round() as usize;
    let z_hi_exact = nx as f64 * h;
    let r_hi_exact = ny as f64 * h;

    let cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [z_hi_exact, r_hi_exact, h],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let eos = IdealGas { gamma: GAMMA, r_gas: R_N2 };
    let exit_cons = eos.prim_to_cons(&case.exit_prim());
    let ambient_cons = eos.prim_to_cons(&case.ambient_prim());

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_p| ambient_cons))
        .add_plugins(cfd_solver::IdealGasPlugin)
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(
            BoundaryRegistry::default()
                .with(BoundarySide::XLo, AmbientFarfield { ambient: ambient_cons, p_a: case.pa_pa })
                .with(BoundarySide::XHi, SlipWall)
                .with(BoundarySide::YLo, AxisSymmetry)
                .with(BoundarySide::YHi, AmbientFarfield { ambient: ambient_cons, p_a: case.pa_pa })
                .with(BoundarySide::ZLo, SlipWall)
                .with(BoundarySide::ZHi, SlipWall),
        ))
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc().with_muscl(limiter))
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(
            SolverConfig {
                cfl,
                fixed_dt: None,
                viscous: false,
            },
        ));

    // Override air EOS from IdealGasPlugin with N₂ (gamma=1.4, R=296.803).
    app.add_resource(eos);
    app.add_resource(EosResource(Arc::new(eos)));
    app.add_resource(NozzleInflow {
        exit_cons,
        radius: 0.5 * DE,
    });
    app.add_resource(SlopeGuardStats::default());

    // Uniform supersonic nozzle-exit inflow on XLo (r < De/2) runs in Boundary
    // immediately after BoundaryPlugin's boundary_system.
    app.add_update_system(nozzle_inflow_ghost_system, MeshScheduleSet::Boundary);
    // Positivity-admissible slope guard runs in PreFlux right after compute_slopes_system.
    app.add_update_system(slope_positivity_guard_system, MeshScheduleSet::PreFlux);
    app.prepare();

    let d_eff = {
        let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
        effective_nozzle_diameter_rz(&mesh)
    };
    let t_cross = (case.z_max + case.r_max) / case.ue_m_s;

    let t0_wall = Instant::now();
    let mut step = 0_usize;
    let mut converged = false;
    let mut hit_wall_cap = false;
    let mut stable_streak = 0_usize;
    let mut prev_p14: Option<f64> = None;
    let mut prev_pstag: Option<f64> = None;
    let mut history = Vec::new();

    // Time-averaging accumulators for crossings >= 3.0
    let mut avg_samples = 0_usize;
    let mut sum_plate_p = vec![0.0_f64; ny];
    let mut sum_plate_ur = vec![0.0_f64; ny];
    let mut sum_cl_mach = vec![0.0_f64; nx];
    let mut sum_cl_p = vec![0.0_f64; nx];
    let mut sum_cl_rho = vec![0.0_f64; nx];
    let mut p_1p4_series: Vec<f64> = Vec::new();
    let mut p_stag_series: Vec<f64> = Vec::new();
    let mut cf_series: Vec<f64> = Vec::new();

    let dump_field = field_out_path.is_some();
    let mut sum_field_rho = if dump_field { vec![0.0_f64; nx * ny] } else { Vec::new() };
    let mut sum_field_mach = if dump_field { vec![0.0_f64; nx * ny] } else { Vec::new() };
    let mut sum_field_p = if dump_field { vec![0.0_f64; nx * ny] } else { Vec::new() };

    loop {
        app.run();
        step += 1;

        let sim_time = app.get_resource_ref::<SolverState>().unwrap().time;
        let crossings = sim_time / t_cross;
        let wall_secs = t0_wall.elapsed().as_secs_f64();

        if crossings >= 3.0 && step.is_multiple_of(10) {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let cl = extract_centreline(&mesh, &state, &eos, d_eff);
            for (k, pt) in cl.iter().enumerate() {
                sum_cl_mach[k] += pt.mach;
                sum_cl_p[k] += pt.p_pa;
                sum_cl_rho[k] += pt.rho;
            }
            let (ps, p14, cf, prof) = extract_plate_profile(&mesh, &state, &eos, &case, d_eff);
            for (j, pt) in prof.iter().enumerate() {
                sum_plate_p[j] += pt.p_pa;
                sum_plate_ur[j] += pt.u_r_m_s;
            }
            p_stag_series.push(ps);
            p_1p4_series.push(p14);
            cf_series.push(cf);

            if dump_field {
                for i in 0..nx {
                    for j in 0..ny {
                        let c = mesh.idx(i, j, 0);
                        let prim = eos.cons_to_prim(&state.u[c]);
                        let a = eos.sound_speed(&state.u[c]);
                        let speed = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                        let mach = if a.is_finite() && a > 0.0 { speed / a } else { 0.0 };
                        let idx = i * ny + j;
                        sum_field_rho[idx] += prim.rho;
                        sum_field_mach[idx] += mach;
                        sum_field_p[idx] += prim.p;
                    }
                }
            }
            avg_samples += 1;
        }

        if step.is_multiple_of(100) || crossings >= max_crossings || wall_secs >= max_secs {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let cl = extract_centreline(&mesh, &state, &eos, d_eff);
            let (_, plate_s) = locate_shocks(&cl);
            let (p_stag, p_1p4, c_f, _) = extract_plate_profile(&mesh, &state, &eos, &case, d_eff);
            history.push(HistoryPoint {
                step,
                crossings,
                p_1p4_pa: p_1p4,
                p_stag_pa: p_stag,
                c_f,
                z_shock_over_de: plate_s,
            });
            if crossings >= 3.0 {
                if let (Some(pp14), Some(pps)) = (prev_p14, prev_pstag) {
                    let d14 = (p_1p4 - pp14).abs() / pp14.abs().max(1.0);
                    let dps = (p_stag - pps).abs() / pps.abs().max(1.0);
                    if d14 < 2e-3 && dps < 2e-3 {
                        stable_streak += 1;
                    } else {
                        stable_streak = 0;
                    }
                }
            }
            prev_p14 = Some(p_1p4);
            prev_pstag = Some(p_stag);
            if stable_streak >= 6 && crossings >= 5.0 {
                converged = true;
                break;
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

    let mut cl = extract_centreline(&mesh, &state, &eos, d_eff);
    if avg_samples > 0 {
        let inv = 1.0 / avg_samples as f64;
        for (k, pt) in cl.iter_mut().enumerate() {
            pt.mach = sum_cl_mach[k] * inv;
            pt.p_pa = sum_cl_p[k] * inv;
            pt.rho = sum_cl_rho[k] * inv;
        }
    }
    let (first_s, plate_s) = locate_shocks(&cl);
    let standoff = plate_s.map(|zs| h_over_de as f64 - zs);

    let (_, _, _, mut prof) = extract_plate_profile(&mesh, &state, &eos, &case, d_eff);
    let dr = mesh.spacing(1, 0);
    if avg_samples > 0 {
        let inv = 1.0 / avg_samples as f64;
        for (j, pt) in prof.iter_mut().enumerate() {
            pt.p_pa = sum_plate_p[j] * inv;
            pt.u_r_m_s = sum_plate_ur[j] * inv;
        }
    }

    let p_stag_pa = prof[0].p_pa;
    let p_plate_at_1p4_pa = interpolate_radial_pressure(&prof, X_PRIME_TARGET);
    let mut force_p = 0.0_f64;
    let mut p_max_pa = f64::NEG_INFINITY;
    let mut r_pmax_over_de = 0.0_f64;
    let mut p_min_pa = f64::INFINITY;
    let mut r_pmin_over_de = 0.0_f64;
    for pt in &prof {
        let r = pt.r_over_de * d_eff;
        force_p += (pt.p_pa - case.pa_pa) * std::f64::consts::TAU * r * dr;
        if pt.p_pa > p_max_pa {
            p_max_pa = pt.p_pa;
            r_pmax_over_de = pt.r_over_de;
        }
        if pt.r_over_de <= 5.0 && pt.p_pa < p_min_pa {
            p_min_pa = pt.p_pa;
            r_pmin_over_de = pt.r_over_de;
        }
    }
    let a_e = std::f64::consts::FRAC_PI_4 * d_eff * d_eff;
    let c_f = force_p / (case.row.p0_pa * a_e);
    let has_suction_region = p_min_pa < 0.95 * case.pa_pa;
    let double_peaked = p_max_pa > 1.10 * p_stag_pa && r_pmax_over_de > 0.5;

    let std_dev = |xs: &[f64]| -> Option<f64> {
        if xs.len() < 2 {
            return None;
        }
        let m = xs.iter().sum::<f64>() / xs.len() as f64;
        let v = xs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / xs.len() as f64;
        Some(v.sqrt())
    };

    if let Some(fpath) = field_out_path {
        let z_over_de: Vec<f64> = (0..nx)
            .map(|i| mesh.physical_point(mesh.cell_centroid(mesh.idx(i, 0, 0)))[0] / d_eff)
            .collect();
        let r_over_de: Vec<f64> = (0..ny)
            .map(|j| mesh.cell_radius(mesh.idx(0, j, 0)) / d_eff)
            .collect();
        let (rho_arr, mach_arr, p_arr) = if avg_samples > 0 {
            let inv = 1.0 / avg_samples as f64;
            (
                sum_field_rho.into_iter().map(|v| v * inv).collect(),
                sum_field_mach.into_iter().map(|v| v * inv).collect(),
                sum_field_p.into_iter().map(|v| v * inv).collect(),
            )
        } else {
            let mut r_v = Vec::with_capacity(nx * ny);
            let mut m_v = Vec::with_capacity(nx * ny);
            let mut p_v = Vec::with_capacity(nx * ny);
            for i in 0..nx {
                for j in 0..ny {
                    let c = mesh.idx(i, j, 0);
                    let prim = eos.cons_to_prim(&state.u[c]);
                    let a = eos.sound_speed(&state.u[c]);
                    let speed = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                    r_v.push(prim.rho);
                    m_v.push(if a.is_finite() && a > 0.0 { speed / a } else { 0.0 });
                    p_v.push(prim.p);
                }
            }
            (r_v, m_v, p_v)
        };
        let snap = FieldSnapshot {
            case_id: case_id.clone(),
            h_over_de,
            cells_per_de,
            nx,
            ny,
            z_over_de,
            r_over_de,
            rho: rho_arr,
            mach: mach_arr,
            p_pa: p_arr,
        };
        if let Some(parent) = fpath.parent() {
            std::fs::create_dir_all(parent).expect("create field output dir");
        }
        std::fs::write(&fpath, serde_json::to_string(&snap).expect("serialize field"))
            .expect("write field JSON");
    }

    let rec = RunRecord {
        case_id: case_id.clone(),
        host: host_name(),
        arch: std::env::consts::ARCH.to_string(),
        limiter: limiter_str,
        h_over_de,
        cells_per_de,
        nx,
        ny,
        de_m: DE,
        de_eff_over_de: d_eff / DE,
        area_ratio: AREA_RATIO,
        gamma: GAMMA,
        r_gas: R_N2,
        p0_pa: case.row.p0_pa,
        t0_k: case.row.t0_k,
        pa_pa: case.pa_pa,
        pa_lo_pa: case.row.pa_lo_pa,
        pa_hi_pa: case.row.pa_hi_pa,
        me_isentropic: case.me,
        pe_pa: case.pe_pa,
        te_k: case.te_k,
        ue_m_s: case.ue_m_s,
        mdot_g_s: case.mdot_g_s,
        pe_over_pa: case.pe_pa / case.pa_pa,
        steps: step,
        sim_time,
        crossings,
        wall_secs,
        max_secs,
        converged,
        hit_wall_cap,
        avg_samples,
        positivity,
        p_plate_at_1p4_pa,
        p_plate_at_1p4_std_pa: std_dev(&p_1p4_series),
        p_stag_pa,
        p_stag_std_pa: std_dev(&p_stag_series),
        p_max_pa,
        r_pmax_over_de,
        p_min_pa,
        r_pmin_over_de,
        has_suction_region,
        double_peaked,
        c_f,
        c_f_std: std_dev(&cf_series),
        c_f_theory: case.cf_theory(),
        z_first_shock_over_de: first_s,
        z_plate_shock_over_de: plate_s,
        standoff_over_de: standoff,
        history,
        radial_profile: prof,
        centreline: cl,
    };

    let json = serde_json::to_string_pretty(&rec).expect("serialize RunRecord");
    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).expect("create output dir");
        }
        std::fs::write(&path, &json).expect("write JSON");
        eprintln!(
            "[{case_id}] h/De={h_over_de} n={cells_per_de} | steps={step} cross={crossings:.2} wall={wall_secs:.1}s conv={converged} p(1.4)={p_plate_at_1p4_pa:.1} Pa p_stag={p_stag_pa:.1} Pa p_max={p_max_pa:.1}@{r_pmax_over_de:.2} p_min={p_min_pa:.1}@{r_pmin_over_de:.2} bad={}",
            positivity.worst_bad_cells,
        );
    } else {
        println!("{json}");
    }
}
