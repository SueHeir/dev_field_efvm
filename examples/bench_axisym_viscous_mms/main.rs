//! 4-level manufactured-solution (MMS) + exact cylindrical verification harness
//! for `field_efvm_solver`'s 2-D axisymmetric `(r, z)` viscous stress, hoop-stress,
//! and heat-conduction operator.
//!
//! Gates:
//! 1. Three 4-level MMS ladders (`N = 16, 32, 64, 128`) with Sutherland `μ(T)`
//!    and `k(T)` (`Pr = 0.72`):
//!    - `mms-annulus-uniform-sutherland`: full 2-D swirling non-solenoidal MMS
//!    - `mms-annulus-stretched-sutherland`: same MMS on a stretched `(r, z)` mesh
//!    - `mms-axis-regular-sutherland`: axis-regular MMS touching `r = 0`
//!
//!    All 6 quantities (`div_tau_r`, `div_tau_z`, `div_tau_theta`, `work`,
//!    `conduction`, `energy`) are gated separately at 2nd order.
//! 2. Exact cylindrical analytical & `r = 0` regularity checks:
//!    - Hagen-Poiseuille pipe flow (exact `div_tau_z` to machine precision +
//!      2nd-order viscous heating `work`)
//!    - Axial cylindrical Couette flow with viscous heating + isothermal walls
//!    - Azimuthal Taylor-Couette flow (exercises `+τ_rθ/r` hoop stress)
//!    - Hollow-cylinder radial heat conduction (both constant `k` and
//!      Kirchhoff-exact Sutherland `k(T)`)
//!    - `r = 0` axis-regularity suite (linear straining hoop cancellation,
//!      solid-body rotation, and axis-adjacent cell boundedness as `r_m -> 0`)
//! 3. Negative control (`neg-no-hoop`): dropping `-τ_θθ/r` collapses `div_tau_r`
//!    order to ~0, proving the gate catches a missing hoop-stress term.

#[path = "../_sweeplib/host_label.rs"]
mod host_label;

mod field;

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use field_efvm_eos::{IdealGas, Prandtl, Viscosity};
use field_efvm_solver::{
    assemble_axisym_viscous_with_workspace, axisym_cell_contribution, axisym_radial_face_flux,
    populate_axisym_workspace, AxisymAxes, AxisymViscousWorkspace,
};
use field_efvm_state::{CfdState, ConsVar, SolidWallThermal};
use field::{
    continuum_rhs, mms_annulus, mms_axis_regular, radial_conduction_sutherland_temp,
    self_check_field, AxisymFieldJet, Transport,
};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};

// ─── Declared Pass Bands (fixed before running) ──────────────────────────────

const ORDER_FIT_LO: f64 = 1.75;
const ORDER_FIT_HI: f64 = 2.25;
const ORDER_PAIR_LO: f64 = 1.80;
const ORDER_PAIR_HI: f64 = 2.20;
const SELF_CHECK_TOL: f64 = 1e-7;
const EXACT_REL_TOL: f64 = 1e-11;
const MIN_STRETCH_RATIO: f64 = 3.5;

const QTY_NAMES: [&str; 6] = [
    "div_tau_r",
    "div_tau_z",
    "div_tau_theta",
    "work",
    "conduction",
    "energy",
];

// ─── Mesh Builders ───────────────────────────────────────────────────────────

fn make_mesh(
    nr: usize,
    nz: usize,
    r_lo: f64,
    r_hi: f64,
    z_lo: f64,
    z_hi: f64,
    stretched: bool,
) -> UniformMesh {
    let (r_edges, z_edges) = if stretched {
        // Exponential clustering toward r_lo (boundary-layer style) and
        // symmetric tanh clustering in z. Both maps are fixed smooth functions
        // of xi in [0, 1] as N grows.
        let beta_r = 2.2_f64;
        let r_e: Vec<f64> = (0..=nr)
            .map(|i| {
                let xi = i as f64 / nr as f64;
                r_lo + (r_hi - r_lo) * (1.0 - (-beta_r * xi).exp()) / (1.0 - (-beta_r).exp())
            })
            .collect();
        let beta_z = 1.6_f64;
        let z_e: Vec<f64> = (0..=nz)
            .map(|j| {
                let eta = j as f64 / nz as f64;
                z_lo + 0.5
                    * (z_hi - z_lo)
                    * (1.0 + (beta_z * (2.0 * eta - 1.0)).tanh() / beta_z.tanh())
            })
            .collect();
        (Some(r_e), Some(z_e))
    } else {
        (None, None)
    };

    UniformMesh::from_config(&UniformMeshConfig {
        nx: nr,
        ny: nz,
        nz: 1,
        ng: 2,
        bounds_lo: [r_lo, z_lo, 0.0],
        bounds_hi: [r_hi, z_hi, 1.0],
        x_edges: r_edges,
        y_edges: z_edges,
        z_edges: None,
    })
}

fn fill_state_from_fn(
    mesh: &UniformMesh,
    gas: &IdealGas,
    axes: AxisymAxes,
    f: impl Fn(f64, f64) -> ([f64; 3], f64),
) -> CfdState {
    let n = mesh.n_cells_total();
    let mut u = vec![ConsVar::ZERO; n];
    for (c, slot) in u.iter_mut().enumerate() {
        let xc = mesh.cell_centroid(c);
        let r = xc[axes.radial_axis];
        let z = xc[axes.axial_axis];
        let ([ur, uz, ut], temp) = f(r, z);
        let mut vel = [0.0; 3];
        vel[axes.radial_axis] = ur;
        vel[axes.axial_axis] = uz;
        vel[axes.azimuthal_axis()] = ut;
        let rho = 1.2;
        let p = rho * gas.r_gas * temp;
        let ke = 0.5 * rho * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
        *slot = ConsVar::new(
            rho,
            rho * vel[0],
            rho * vel[1],
            rho * vel[2],
            p / (gas.gamma - 1.0) + ke,
        );
    }
    CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] }
}

// ─── Convergence Fit Helpers ─────────────────────────────────────────────────

fn fit_order(hs: &[f64], errs: &[f64]) -> f64 {
    assert_eq!(hs.len(), errs.len());
    let n = hs.len() as f64;
    let xs: Vec<f64> = hs.iter().map(|h| h.ln()).collect();
    let ys: Vec<f64> = errs.iter().map(|e| e.max(1e-300).ln()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    num / den
}

fn pair_order(h_coarse: f64, e_coarse: f64, h_fine: f64, e_fine: f64) -> f64 {
    (e_coarse / e_fine).ln() / (h_coarse / h_fine).ln()
}

fn is_monotone_decreasing(errs: &[f64]) -> bool {
    errs.windows(2).all(|w| w[1] < w[0])
}

// ─── Output Schemas ──────────────────────────────────────────────────────────

struct LevelErrorRow {
    n: usize,
    h: f64,
    l2_abs: f64,
    l2_rel: f64,
    linf_abs: f64,
}

struct OrderGate {
    case: String,
    quantity: String,
    levels: Vec<LevelErrorRow>,
    fitted_order: f64,
    finest_pair_order: f64,
    monotone: bool,
    pass: bool,
}

struct ExactCheckResult {
    name: String,
    description: String,
    value: f64,
    threshold: f64,
    pass: bool,
}

struct NegControlResult {
    name: String,
    case: String,
    quantity: String,
    fitted_order: f64,
    finest_rel_err: f64,
    detected_failure: bool,
}

struct GateReport {
    host: String,
    arch: String,
    os: String,
    levels: Vec<usize>,
    elapsed_secs: f64,
    self_check_worst_rel: f64,
    self_check_pass: bool,
    bitwise_rhs_cells_checked: usize,
    bitwise_rhs_pass: bool,
    allocation_free_pass: bool,
    min_stretch_ratio: f64,
    stretch_pass: bool,
    order_gates: Vec<OrderGate>,
    exact_checks: Vec<ExactCheckResult>,
    negative_control: NegControlResult,
    gates_passed: usize,
    gates_total: usize,
    pass: bool,
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

impl GateReport {
    fn to_json_pretty(&self) -> String {
        let mut out = String::new();
        out.push_str("{\n");
        out.push_str(&format!("  \"host\": \"{}\",\n", json_escape(&self.host)));
        out.push_str(&format!("  \"arch\": \"{}\",\n", json_escape(&self.arch)));
        out.push_str(&format!("  \"os\": \"{}\",\n", json_escape(&self.os)));
        let lvls: Vec<String> = self.levels.iter().map(|n| n.to_string()).collect();
        out.push_str(&format!("  \"levels\": [{}],\n", lvls.join(", ")));
        out.push_str(&format!("  \"elapsed_secs\": {:.6},\n", self.elapsed_secs));
        out.push_str("  \"bands\": {\n");
        out.push_str(&format!("    \"order_fit_lo\": {:.4},\n", ORDER_FIT_LO));
        out.push_str(&format!("    \"order_fit_hi\": {:.4},\n", ORDER_FIT_HI));
        out.push_str(&format!("    \"order_pair_lo\": {:.4},\n", ORDER_PAIR_LO));
        out.push_str(&format!("    \"order_pair_hi\": {:.4},\n", ORDER_PAIR_HI));
        out.push_str(&format!("    \"self_check_tol\": {:.2e},\n", SELF_CHECK_TOL));
        out.push_str(&format!("    \"exact_rel_tol\": {:.2e},\n", EXACT_REL_TOL));
        out.push_str(&format!("    \"min_stretch_ratio\": {:.4}\n", MIN_STRETCH_RATIO));
        out.push_str("  },\n");
        out.push_str(&format!("  \"self_check_worst_rel\": {:.12e},\n", self.self_check_worst_rel));
        out.push_str(&format!("  \"self_check_pass\": {},\n", self.self_check_pass));
        out.push_str(&format!(
            "  \"bitwise_rhs_cells_checked\": {},\n",
            self.bitwise_rhs_cells_checked
        ));
        out.push_str(&format!("  \"bitwise_rhs_pass\": {},\n", self.bitwise_rhs_pass));
        out.push_str(&format!("  \"allocation_free_pass\": {},\n", self.allocation_free_pass));
        out.push_str(&format!("  \"min_stretch_ratio\": {:.6},\n", self.min_stretch_ratio));
        out.push_str(&format!("  \"stretch_pass\": {},\n", self.stretch_pass));

        out.push_str("  \"order_gates\": [\n");
        for (idx, g) in self.order_gates.iter().enumerate() {
            out.push_str("    {\n");
            out.push_str(&format!("      \"case\": \"{}\",\n", json_escape(&g.case)));
            out.push_str(&format!("      \"quantity\": \"{}\",\n", json_escape(&g.quantity)));
            out.push_str(&format!("      \"fitted_order\": {:.8},\n", g.fitted_order));
            out.push_str(&format!("      \"finest_pair_order\": {:.8},\n", g.finest_pair_order));
            out.push_str(&format!("      \"monotone\": {},\n", g.monotone));
            out.push_str(&format!("      \"pass\": {},\n", g.pass));
            out.push_str("      \"levels\": [\n");
            for (li, r) in g.levels.iter().enumerate() {
                out.push_str(&format!(
                    "        {{\"n\": {}, \"h\": {:.12e}, \"l2_abs\": {:.12e}, \"l2_rel\": {:.12e}, \"linf_abs\": {:.12e}}}{}\n",
                    r.n,
                    r.h,
                    r.l2_abs,
                    r.l2_rel,
                    r.linf_abs,
                    if li + 1 < g.levels.len() { "," } else { "" }
                ));
            }
            out.push_str("      ]\n");
            out.push_str(&format!(
                "    }}{}\n",
                if idx + 1 < self.order_gates.len() { "," } else { "" }
            ));
        }
        out.push_str("  ],\n");

        out.push_str("  \"exact_checks\": [\n");
        for (idx, c) in self.exact_checks.iter().enumerate() {
            out.push_str(&format!(
                "    {{\"name\": \"{}\", \"description\": \"{}\", \"value\": {:.12e}, \"threshold\": {:.12e}, \"pass\": {}}}{}\n",
                json_escape(&c.name),
                json_escape(&c.description),
                c.value,
                c.threshold,
                c.pass,
                if idx + 1 < self.exact_checks.len() { "," } else { "" }
            ));
        }
        out.push_str("  ],\n");

        let nc = &self.negative_control;
        out.push_str(&format!(
            "  \"negative_control\": {{\"name\": \"{}\", \"case\": \"{}\", \"quantity\": \"{}\", \"fitted_order\": {:.8}, \"finest_rel_err\": {:.12e}, \"detected_failure\": {}}},\n",
            json_escape(&nc.name),
            json_escape(&nc.case),
            json_escape(&nc.quantity),
            nc.fitted_order,
            nc.finest_rel_err,
            nc.detected_failure
        ));
        out.push_str(&format!("  \"gates_passed\": {},\n", self.gates_passed));
        out.push_str(&format!("  \"gates_total\": {},\n", self.gates_total));
        out.push_str(&format!("  \"pass\": {}\n", self.pass));
        out.push_str("}\n");
        out
    }
}

// ─── MMS Ladder Evaluation ───────────────────────────────────────────────────

struct MmsCaseSpec<'a> {
    name: &'a str,
    r_range: (f64, f64),
    z_range: (f64, f64),
    stretched: bool,
    includes_axis: bool,
    jet_fn: fn(f64, f64) -> AxisymFieldJet,
}

#[allow(clippy::too_many_arguments)]
fn run_mms_case(
    spec: &MmsCaseSpec<'_>,
    levels: &[usize],
    tr: &Transport,
    bitwise_cells: &mut usize,
    bitwise_ok: &mut bool,
    alloc_free_ok: &mut bool,
    min_stretch_seen: &mut f64,
    axis_linf_errs: &mut Vec<f64>,
) -> Vec<OrderGate> {
    let axes = AxisymAxes::RZ_XY;
    let mut per_qty_rows: [Vec<LevelErrorRow>; 6] = Default::default();

    for &n in levels {
        let mesh = make_mesh(
            n,
            n,
            spec.r_range.0,
            spec.r_range.1,
            spec.z_range.0,
            spec.z_range.1,
            spec.stretched,
        );

        if spec.stretched {
            let mut dr_min = f64::INFINITY;
            let mut dr_max = 0.0f64;
            let mut dz_min = f64::INFINITY;
            let mut dz_max = 0.0f64;
            for i in 0..n {
                let dr = mesh.spacing(0, i);
                let dz = mesh.spacing(1, i);
                dr_min = dr_min.min(dr);
                dr_max = dr_max.max(dr);
                dz_min = dz_min.min(dz);
                dz_max = dz_max.max(dz);
            }
            let ratio = (dr_max / dr_min).min(dz_max / dz_min);
            *min_stretch_seen = min_stretch_seen.min(ratio);
        }

        let mut state = fill_state_from_fn(&mesh, &tr.gas, axes, |r, z| {
            let j = (spec.jet_fn)(r, z);
            ([j.u_r.val, j.u_z.val, j.u_t.val], j.temp.val)
        });

        let mut ws = AxisymViscousWorkspace::default();
        // Call 1: sizes workspace and populates state.rhs.
        assemble_axisym_viscous_with_workspace(
            &mesh,
            &mut state,
            None,
            &tr.gas,
            &tr.visc,
            tr.pr,
            axes,
            SolidWallThermal::Adiabatic,
            &mut ws,
        );

        // Call 2: verify allocation-free workspace reuse.
        let ptr_before = ws.u_r.as_ptr();
        let cap_before = ws.u_r.capacity();
        state.rhs.fill(ConsVar::ZERO);
        assemble_axisym_viscous_with_workspace(
            &mesh,
            &mut state,
            None,
            &tr.gas,
            &tr.visc,
            tr.pr,
            axes,
            SolidWallThermal::Adiabatic,
            &mut ws,
        );
        if ws.u_r.as_ptr() != ptr_before || ws.u_r.capacity() != cap_before {
            *alloc_free_ok = false;
        }

        // Accumulate cylindrical-volume-weighted L2 errors over inner region.
        // Note: when `includes_axis == true`, `ir = 0` IS included because the
        // symmetry axis face has `r_lo_f = 0` (no one-sided ghost contamination).
        let ir_start = if spec.includes_axis { 0 } else { 1 };
        let ir_end = n - 1;
        let iz_start = 1;
        let iz_end = n - 1;

        let mut vol_sum = 0.0;
        let mut err_sq = [0.0f64; 6];
        let mut ref_sq = [0.0f64; 6];
        let mut linf = [0.0f64; 6];
        let mut axis_cell_linf = 0.0f64;

        for iz in 0..n {
            let dz = ws.face_z[iz + 1] - ws.face_z[iz];
            for ir in 0..n {
                let r_lo = ws.face_r[ir];
                let r_hi = ws.face_r[ir + 1];
                let r_m = 0.5 * (r_lo + r_hi);
                let dr = r_hi - r_lo;
                let c = mesh.idx(ir, iz, 0);

                let contrib = axisym_cell_contribution(
                    &mesh,
                    &ws,
                    None,
                    axes,
                    SolidWallThermal::Adiabatic,
                    ir,
                    iz,
                    0,
                );

                // Bitwise verification against assemble_axisym_viscous_with_workspace.
                let rhs = state.rhs[c];
                *bitwise_cells += 1;
                if rhs.rho_u.to_bits() != contrib.div_tau_r.to_bits()
                    || rhs.rho_v.to_bits() != contrib.div_tau_z.to_bits()
                    || rhs.rho_w.to_bits() != contrib.div_tau_theta.to_bits()
                    || rhs.rho_e.to_bits() != contrib.energy.to_bits()
                {
                    *bitwise_ok = false;
                }

                if ir < ir_start || ir >= ir_end || iz < iz_start || iz >= iz_end {
                    continue;
                }

                let z_m = 0.5 * (ws.face_z[iz] + ws.face_z[iz + 1]);
                let exact = continuum_rhs(r_m, &(spec.jet_fn)(r_m, z_m), tr);
                let num = [
                    contrib.div_tau_r,
                    contrib.div_tau_z,
                    contrib.div_tau_theta,
                    contrib.work,
                    contrib.conduction,
                    contrib.energy,
                ];
                let ex = [
                    exact.div_tau_r,
                    exact.div_tau_z,
                    exact.div_tau_theta,
                    exact.work,
                    exact.conduction,
                    exact.energy,
                ];

                let v_cyl = r_m * dr * dz;
                vol_sum += v_cyl;
                for q in 0..6 {
                    let diff = (num[q] - ex[q]).abs();
                    assert!(diff.is_finite(), "non-finite error in {} at ({ir},{iz})", spec.name);
                    err_sq[q] += v_cyl * diff * diff;
                    ref_sq[q] += v_cyl * ex[q] * ex[q];
                    linf[q] = linf[q].max(diff);
                    if spec.includes_axis && ir == 0 {
                        let scale = ex[q].abs().max(1.0);
                        axis_cell_linf = axis_cell_linf.max(diff / scale);
                    }
                }
            }
        }

        if spec.includes_axis {
            axis_linf_errs.push(axis_cell_linf);
        }

        let h = ((spec.r_range.1 - spec.r_range.0) / n as f64)
            .hypot((spec.z_range.1 - spec.z_range.0) / n as f64)
            / 2.0_f64.sqrt();

        for q in 0..6 {
            let l2_abs = (err_sq[q] / vol_sum).sqrt();
            let ref_l2 = (ref_sq[q] / vol_sum).sqrt();
            let l2_rel = l2_abs / ref_l2.max(1e-30);
            per_qty_rows[q].push(LevelErrorRow { n, h, l2_abs, l2_rel, linf_abs: linf[q] });
        }
    }

    let mut gates = Vec::with_capacity(6);
    for (q, rows) in per_qty_rows.into_iter().enumerate() {
        let hs: Vec<f64> = rows.iter().map(|r| r.h).collect();
        let errs: Vec<f64> = rows.iter().map(|r| r.l2_abs).collect();
        let fitted = fit_order(&hs, &errs);
        let k = rows.len();
        let finest_pair = pair_order(hs[k - 2], errs[k - 2], hs[k - 1], errs[k - 1]);
        let monotone = is_monotone_decreasing(&errs);
        let pass = monotone
            && (ORDER_FIT_LO..=ORDER_FIT_HI).contains(&fitted)
            && (ORDER_PAIR_LO..=ORDER_PAIR_HI).contains(&finest_pair);
        gates.push(OrderGate {
            case: spec.name.to_string(),
            quantity: QTY_NAMES[q].to_string(),
            levels: rows,
            fitted_order: fitted,
            finest_pair_order: finest_pair,
            monotone,
            pass,
        });
    }
    gates
}

// ─── Exact Cylindrical Analytical & Axis-Regularity Checks ───────────────────

fn run_exact_cylindrical_suite(
    levels: &[usize],
    gas: &IdealGas,
    pr: Prandtl,
    axis_linf_errs: &[f64],
) -> (Vec<OrderGate>, Vec<ExactCheckResult>) {
    let axes = AxisymAxes::RZ_XY;
    let mu_const = 0.25;
    let tr_const = Transport { gas: *gas, visc: Viscosity::Constant(mu_const), pr };
    let tr_suth = Transport { gas: *gas, visc: Viscosity::Sutherland, pr };

    let mut order_gates = Vec::new();
    let mut exact_checks = Vec::new();

    // ── Check A: Hagen-Poiseuille pipe flow r in [0, R] ──────────────────────
    {
        let r_pipe = 0.5;
        let u_max = 10.0;
        let expected_rz = -4.0 * mu_const * u_max / (r_pipe * r_pipe);
        let mut worst_rel_mom = 0.0f64;
        let mut work_rows = Vec::new();

        for &n in levels {
            let mesh = make_mesh(n, 8, 0.0, r_pipe, 0.0, 0.8, false);
            let state = fill_state_from_fn(&mesh, gas, axes, |r, _z| {
                let uz = u_max * (1.0 - (r / r_pipe).powi(2));
                ([0.0, uz, 0.0], 300.0)
            });
            let mut ws = AxisymViscousWorkspace::default();
            populate_axisym_workspace(
                &mesh,
                &state.u,
                None,
                gas,
                &tr_const.visc,
                pr,
                axes,
                SolidWallThermal::Adiabatic,
                &mut ws,
            );

            let mut vol_sum = 0.0;
            let mut work_err_sq = 0.0;
            let mut work_ref_sq = 0.0;
            let mut work_linf = 0.0f64;

            for iz in 1..7 {
                let dz = ws.face_z[iz + 1] - ws.face_z[iz];
                for ir in 0..n {
                    let r_lo = ws.face_r[ir];
                    let r_hi = ws.face_r[ir + 1];
                    let r_m = 0.5 * (r_lo + r_hi);
                    let dr = r_hi - r_lo;
                    let c = axisym_cell_contribution(
                        &mesh,
                        &ws,
                        None,
                        axes,
                        SolidWallThermal::Adiabatic,
                        ir,
                        iz,
                        0,
                    );
                    let rel = (c.div_tau_z - expected_rz).abs() / expected_rz.abs();
                    worst_rel_mom = worst_rel_mom.max(rel);

                    // Exact div(tau.u) = -4 mu U_max^2 / R^2 * (1 - 2 r^2 / R^2)
                    let ex_work = -4.0 * mu_const * u_max * u_max / (r_pipe * r_pipe)
                        * (1.0 - 2.0 * (r_m / r_pipe).powi(2));
                    let diff = (c.work - ex_work).abs();
                    let v_cyl = r_m * dr * dz;
                    vol_sum += v_cyl;
                    work_err_sq += v_cyl * diff * diff;
                    work_ref_sq += v_cyl * ex_work * ex_work;
                    work_linf = work_linf.max(diff);
                }
            }
            let l2_abs = (work_err_sq / vol_sum).sqrt();
            let l2_rel = l2_abs / (work_ref_sq / vol_sum).sqrt();
            work_rows.push(LevelErrorRow {
                n,
                h: r_pipe / n as f64,
                l2_abs,
                l2_rel,
                linf_abs: work_linf,
            });
        }

        exact_checks.push(ExactCheckResult {
            name: "hagen-poiseuille-exact-momentum".into(),
            description: "Worst relative error of R_{rho u_z} vs -4 mu U_max / R^2 across all 4 levels including r_m = dr/2".into(),
            value: worst_rel_mom,
            threshold: EXACT_REL_TOL,
            pass: worst_rel_mom <= EXACT_REL_TOL,
        });

        let hs: Vec<f64> = work_rows.iter().map(|r| r.h).collect();
        let errs: Vec<f64> = work_rows.iter().map(|r| r.l2_abs).collect();
        let fitted = fit_order(&hs, &errs);
        let k = work_rows.len();
        let pair = pair_order(hs[k - 2], errs[k - 2], hs[k - 1], errs[k - 1]);
        let mono = is_monotone_decreasing(&errs);
        order_gates.push(OrderGate {
            case: "hagen-poiseuille".into(),
            quantity: "work".into(),
            levels: work_rows,
            fitted_order: fitted,
            finest_pair_order: pair,
            monotone: mono,
            pass: mono
                && (ORDER_FIT_LO..=ORDER_FIT_HI).contains(&fitted)
                && (ORDER_PAIR_LO..=ORDER_PAIR_HI).contains(&pair),
        });
    }

    // ── Check B: Axial Cylindrical Couette with viscous heating ──────────────
    {
        let r1: f64 = 0.4;
        let r2: f64 = 1.2;
        let u0: f64 = 25.0;
        let t1: f64 = 300.0;
        let t2: f64 = 450.0;
        let k_const = tr_const.k_and_dk_dt(300.0).0;
        let ln_ratio = (r2 / r1).ln();
        let scale_mom = mu_const * u0 / (r1 * r1);
        let scale_eng = k_const * (t2 - t1).abs() / (r1 * r1);

        let mut mom_rows = Vec::new();
        let mut eng_rows = Vec::new();

        for &n in levels {
            let mesh = make_mesh(n, 8, r1, r2, 0.0, 0.8, false);
            let state = fill_state_from_fn(&mesh, gas, axes, |r, _z| {
                let eta = (r / r1).ln() / ln_ratio;
                let uz = u0 * eta;
                let temp =
                    t1 + (t2 - t1) * eta + (mu_const * u0 * u0 / (2.0 * k_const)) * eta * (1.0 - eta);
                ([0.0, uz, 0.0], temp)
            });
            let mut ws = AxisymViscousWorkspace::default();
            populate_axisym_workspace(
                &mesh,
                &state.u,
                None,
                gas,
                &tr_const.visc,
                pr,
                axes,
                SolidWallThermal::Adiabatic,
                &mut ws,
            );

            let mut vol_sum = 0.0;
            let mut mom_sq = 0.0;
            let mut eng_sq = 0.0;
            let mut mom_linf = 0.0f64;
            let mut eng_linf = 0.0f64;
            for iz in 1..7 {
                let dz = ws.face_z[iz + 1] - ws.face_z[iz];
                for ir in 0..n {
                    let r_lo = ws.face_r[ir];
                    let r_hi = ws.face_r[ir + 1];
                    let r_m = 0.5 * (r_lo + r_hi);
                    let dr = r_hi - r_lo;
                    let c = axisym_cell_contribution(
                        &mesh,
                        &ws,
                        None,
                        axes,
                        SolidWallThermal::Adiabatic,
                        ir,
                        iz,
                        0,
                    );
                    let v_cyl = r_m * dr * dz;
                    vol_sum += v_cyl;
                    mom_sq += v_cyl * c.div_tau_z * c.div_tau_z;
                    eng_sq += v_cyl * c.energy * c.energy;
                    mom_linf = mom_linf.max(c.div_tau_z.abs());
                    eng_linf = eng_linf.max(c.energy.abs());
                }
            }
            let h = (r2 - r1) / n as f64;
            let m_l2 = (mom_sq / vol_sum).sqrt();
            let e_l2 = (eng_sq / vol_sum).sqrt();
            mom_rows.push(LevelErrorRow {
                n,
                h,
                l2_abs: m_l2,
                l2_rel: m_l2 / scale_mom,
                linf_abs: mom_linf,
            });
            eng_rows.push(LevelErrorRow {
                n,
                h,
                l2_abs: e_l2,
                l2_rel: e_l2 / scale_eng,
                linf_abs: eng_linf,
            });
        }

        for (qty, rows) in [("div_tau_z", mom_rows), ("energy", eng_rows)] {
            let hs: Vec<f64> = rows.iter().map(|r| r.h).collect();
            let errs: Vec<f64> = rows.iter().map(|r| r.l2_abs).collect();
            let fitted = fit_order(&hs, &errs);
            let k = rows.len();
            let pair = pair_order(hs[k - 2], errs[k - 2], hs[k - 1], errs[k - 1]);
            let mono = is_monotone_decreasing(&errs);
            order_gates.push(OrderGate {
                case: "cylindrical-couette-axial".into(),
                quantity: qty.into(),
                levels: rows,
                fitted_order: fitted,
                finest_pair_order: pair,
                monotone: mono,
                pass: mono
                    && (ORDER_FIT_LO..=ORDER_FIT_HI).contains(&fitted)
                    && (ORDER_PAIR_LO..=ORDER_PAIR_HI).contains(&pair),
            });
        }
    }

    // ── Check C: Azimuthal Taylor-Couette flow u_theta = A r + B / r ─────────
    {
        let r1: f64 = 0.4;
        let r2: f64 = 1.2;
        let omega1: f64 = 12.0;
        let omega2: f64 = 2.0;
        let a_tc = (omega2 * r2 * r2 - omega1 * r1 * r1) / (r2 * r2 - r1 * r1);
        let b_tc = (omega1 - omega2) * r1 * r1 * r2 * r2 / (r2 * r2 - r1 * r1);
        let scale = 2.0 * mu_const * b_tc.abs() / (r1 * r1 * r1);

        let mut tc_rows = Vec::new();
        for &n in levels {
            let mesh = make_mesh(n, 8, r1, r2, 0.0, 0.8, false);
            let state = fill_state_from_fn(&mesh, gas, axes, |r, _z| {
                ([0.0, 0.0, a_tc * r + b_tc / r], 300.0)
            });
            let mut ws = AxisymViscousWorkspace::default();
            populate_axisym_workspace(
                &mesh,
                &state.u,
                None,
                gas,
                &tr_const.visc,
                pr,
                axes,
                SolidWallThermal::Adiabatic,
                &mut ws,
            );

            let mut vol_sum = 0.0;
            let mut err_sq = 0.0;
            let mut linf = 0.0f64;
            for iz in 1..7 {
                let dz = ws.face_z[iz + 1] - ws.face_z[iz];
                for ir in 0..n {
                    let r_lo = ws.face_r[ir];
                    let r_hi = ws.face_r[ir + 1];
                    let r_m = 0.5 * (r_lo + r_hi);
                    let dr = r_hi - r_lo;
                    let c = axisym_cell_contribution(
                        &mesh,
                        &ws,
                        None,
                        axes,
                        SolidWallThermal::Adiabatic,
                        ir,
                        iz,
                        0,
                    );
                    let v_cyl = r_m * dr * dz;
                    vol_sum += v_cyl;
                    err_sq += v_cyl * c.div_tau_theta * c.div_tau_theta;
                    linf = linf.max(c.div_tau_theta.abs());
                }
            }
            let l2_abs = (err_sq / vol_sum).sqrt();
            tc_rows.push(LevelErrorRow {
                n,
                h: (r2 - r1) / n as f64,
                l2_abs,
                l2_rel: l2_abs / scale,
                linf_abs: linf,
            });
        }

        let hs: Vec<f64> = tc_rows.iter().map(|r| r.h).collect();
        let errs: Vec<f64> = tc_rows.iter().map(|r| r.l2_abs).collect();
        let fitted = fit_order(&hs, &errs);
        let k = tc_rows.len();
        let pair = pair_order(hs[k - 2], errs[k - 2], hs[k - 1], errs[k - 1]);
        let mono = is_monotone_decreasing(&errs);
        order_gates.push(OrderGate {
            case: "cylindrical-couette-taylor".into(),
            quantity: "div_tau_theta".into(),
            levels: tc_rows,
            fitted_order: fitted,
            finest_pair_order: pair,
            monotone: mono,
            pass: mono
                && (ORDER_FIT_LO..=ORDER_FIT_HI).contains(&fitted)
                && (ORDER_PAIR_LO..=ORDER_PAIR_HI).contains(&pair),
        });
    }

    // ── Check D: Hollow-cylinder radial heat conduction (const k & Sutherland)
    {
        let r1: f64 = 0.4;
        let r2: f64 = 1.2;
        let t1: f64 = 300.0;
        let t2: f64 = 900.0;
        let ln_ratio = (r2 / r1).ln();
        let k_const = tr_const.k_and_dk_dt(300.0).0;
        let q_prime_exact = -2.0 * std::f64::consts::PI * k_const * (t2 - t1) / ln_ratio;
        let scale_const = k_const * (t2 - t1) / (r1 * r1);
        let scale_suth = tr_suth.k_and_dk_dt(600.0).0 * (t2 - t1) / (r1 * r1);

        let mut const_rows = Vec::new();
        let mut qrate_rows = Vec::new();
        let mut suth_rows = Vec::new();

        for &n in levels {
            let h = (r2 - r1) / n as f64;

            // D1: Constant k
            {
                let mesh = make_mesh(n, 8, r1, r2, 0.0, 0.8, false);
                let state = fill_state_from_fn(&mesh, gas, axes, |r, _z| {
                    let temp = t1 + (t2 - t1) * (r / r1).ln() / ln_ratio;
                    ([0.0, 0.0, 0.0], temp)
                });
                let mut ws = AxisymViscousWorkspace::default();
                populate_axisym_workspace(
                    &mesh,
                    &state.u,
                    None,
                    gas,
                    &tr_const.visc,
                    pr,
                    axes,
                    SolidWallThermal::Adiabatic,
                    &mut ws,
                );

                let mut vol_sum = 0.0;
                let mut err_sq = 0.0;
                let mut linf = 0.0f64;
                for iz in 1..7 {
                    let dz = ws.face_z[iz + 1] - ws.face_z[iz];
                    for ir in 0..n {
                        let r_lo = ws.face_r[ir];
                        let r_hi = ws.face_r[ir + 1];
                        let r_m = 0.5 * (r_lo + r_hi);
                        let dr = r_hi - r_lo;
                        let c = axisym_cell_contribution(
                            &mesh,
                            &ws,
                            None,
                            axes,
                            SolidWallThermal::Adiabatic,
                            ir,
                            iz,
                            0,
                        );
                        let v_cyl = r_m * dr * dz;
                        vol_sum += v_cyl;
                        err_sq += v_cyl * c.conduction * c.conduction;
                        linf = linf.max(c.conduction.abs());
                    }
                }
                let l2_abs = (err_sq / vol_sum).sqrt();
                const_rows.push(LevelErrorRow {
                    n,
                    h,
                    l2_abs,
                    l2_rel: l2_abs / scale_const,
                    linf_abs: linf,
                });

                // Heat rate Q' = 2 pi r_f q_r at mid-annulus radial face.
                let ng = mesh.n_ghost();
                let ir_mid = n / 2;
                let rr = ir_mid + ng;
                let rz = 4 + ng;
                let c_lo = mesh.idx_raw(rr - 1, rz, ng);
                let c_hi = mesh.idx_raw(rr, rz, ng);
                let hr = ws.coord_r[rr] - ws.coord_r[rr - 1];
                let r_f = ws.face_r[ir_mid];
                let w_hi = (r_f - ws.coord_r[rr - 1]) / hr;
                let f = axisym_radial_face_flux(&ws.sample(c_lo), &ws.sample(c_hi), hr, w_hi, r_f);
                let q_prime_num = 2.0 * std::f64::consts::PI * r_f * f.heat;
                let q_err = (q_prime_num - q_prime_exact).abs();
                qrate_rows.push(LevelErrorRow {
                    n,
                    h,
                    l2_abs: q_err,
                    l2_rel: q_err / q_prime_exact.abs(),
                    linf_abs: q_err,
                });
            }

            // D2: Variable Sutherland k(T) (Kirchhoff-exact)
            {
                let mesh = make_mesh(n, 8, r1, r2, 0.0, 0.8, false);
                let state = fill_state_from_fn(&mesh, gas, axes, |r, _z| {
                    let temp = radial_conduction_sutherland_temp(r, r1, r2, t1, t2, &tr_suth);
                    ([0.0, 0.0, 0.0], temp)
                });
                let mut ws = AxisymViscousWorkspace::default();
                populate_axisym_workspace(
                    &mesh,
                    &state.u,
                    None,
                    gas,
                    &tr_suth.visc,
                    pr,
                    axes,
                    SolidWallThermal::Adiabatic,
                    &mut ws,
                );

                let mut vol_sum = 0.0;
                let mut err_sq = 0.0;
                let mut linf = 0.0f64;
                for iz in 1..7 {
                    let dz = ws.face_z[iz + 1] - ws.face_z[iz];
                    for ir in 0..n {
                        let r_lo = ws.face_r[ir];
                        let r_hi = ws.face_r[ir + 1];
                        let r_m = 0.5 * (r_lo + r_hi);
                        let dr = r_hi - r_lo;
                        let c = axisym_cell_contribution(
                            &mesh,
                            &ws,
                            None,
                            axes,
                            SolidWallThermal::Adiabatic,
                            ir,
                            iz,
                            0,
                        );
                        let v_cyl = r_m * dr * dz;
                        vol_sum += v_cyl;
                        err_sq += v_cyl * c.conduction * c.conduction;
                        linf = linf.max(c.conduction.abs());
                    }
                }
                let l2_abs = (err_sq / vol_sum).sqrt();
                suth_rows.push(LevelErrorRow {
                    n,
                    h,
                    l2_abs,
                    l2_rel: l2_abs / scale_suth,
                    linf_abs: linf,
                });
            }
        }

        for (case, qty, rows) in [
            ("radial-conduction-const-k", "conduction", const_rows),
            ("radial-conduction-const-k", "heat_rate_Qprime", qrate_rows),
            ("radial-conduction-sutherland", "conduction", suth_rows),
        ] {
            let hs: Vec<f64> = rows.iter().map(|r| r.h).collect();
            let errs: Vec<f64> = rows.iter().map(|r| r.l2_abs).collect();
            let fitted = fit_order(&hs, &errs);
            let k = rows.len();
            let pair = pair_order(hs[k - 2], errs[k - 2], hs[k - 1], errs[k - 1]);
            let mono = is_monotone_decreasing(&errs);
            order_gates.push(OrderGate {
                case: case.into(),
                quantity: qty.into(),
                levels: rows,
                fitted_order: fitted,
                finest_pair_order: pair,
                monotone: mono,
                pass: mono
                    && (ORDER_FIT_LO..=ORDER_FIT_HI).contains(&fitted)
                    && (ORDER_PAIR_LO..=ORDER_PAIR_HI).contains(&pair),
            });
        }
    }

    // ── Check E: r = 0 Axis-Regularity Exact & Boundedness Checks ────────────
    {
        let a = 1.75;
        let b = -2.5;
        let expected_phi = (4.0 / 3.0) * mu_const * (a - b) * (a - b);
        let mesh = make_mesh(32, 16, 0.0, 1.0, 0.0, 1.0, false);
        let state = fill_state_from_fn(&mesh, gas, axes, |r, z| ([a * r, b * z, 0.0], 300.0));
        let mut ws = AxisymViscousWorkspace::default();
        populate_axisym_workspace(&mesh, &state.u, None, gas, &tr_const.visc, pr, axes, SolidWallThermal::Adiabatic, &mut ws);

        let mut worst_hoop_cancel = 0.0f64;
        let mut worst_phi_rel = 0.0f64;
        for iz in 0..16 {
            for ir in 0..32 {
                let c = axisym_cell_contribution(
                    &mesh,
                    &ws,
                    None,
                    axes,
                    SolidWallThermal::Adiabatic,
                    ir,
                    iz,
                    0,
                );
                worst_hoop_cancel = worst_hoop_cancel.max(c.div_tau_r.abs());
                worst_phi_rel =
                    worst_phi_rel.max((c.energy - expected_phi).abs() / expected_phi);
            }
        }

        exact_checks.push(ExactCheckResult {
            name: "axis-regularity-linear-strain-hoop-cancel".into(),
            description: "Max |R_{rho u_r}| for u_r=ar, u_z=bz on r in [0,1] including r_m=dr/2".into(),
            value: worst_hoop_cancel,
            threshold: EXACT_REL_TOL,
            pass: worst_hoop_cancel <= EXACT_REL_TOL,
        });
        exact_checks.push(ExactCheckResult {
            name: "axis-regularity-linear-strain-dissipation".into(),
            description: "Max relative error of Phi vs (4/3) mu (a-b)^2 on r in [0,1] including r_m=dr/2".into(),
            value: worst_phi_rel,
            threshold: EXACT_REL_TOL,
            pass: worst_phi_rel <= EXACT_REL_TOL,
        });

        // Solid-body rotation right at r = 0.
        let state_rot = fill_state_from_fn(&mesh, gas, axes, |r, _z| ([0.0, 0.0, 3.5 * r], 300.0));
        populate_axisym_workspace(
            &mesh,
            &state_rot.u,
            None,
            gas,
            &tr_const.visc,
            pr,
            axes,
            SolidWallThermal::Adiabatic,
            &mut ws,
        );
        let mut worst_rot = 0.0f64;
        for iz in 0..16 {
            for ir in 0..32 {
                let c = axisym_cell_contribution(
                    &mesh,
                    &ws,
                    None,
                    axes,
                    SolidWallThermal::Adiabatic,
                    ir,
                    iz,
                    0,
                );
                worst_rot = worst_rot
                    .max(c.div_tau_r.abs())
                    .max(c.div_tau_z.abs())
                    .max(c.div_tau_theta.abs())
                    .max(c.energy.abs());
            }
        }
        exact_checks.push(ExactCheckResult {
            name: "axis-regularity-solid-body-rotation".into(),
            description: "Max |RHS| for solid-body rotation u_theta=Omega*r on r in [0,1]".into(),
            value: worst_rot,
            threshold: EXACT_REL_TOL,
            pass: worst_rot <= EXACT_REL_TOL,
        });

        // Axis-adjacent cell L_inf boundedness and monotone decrease on mms-axis-regular.
        let axis_mono = is_monotone_decreasing(axis_linf_errs);
        let axis_finest = *axis_linf_errs.last().unwrap_or(&f64::INFINITY);
        exact_checks.push(ExactCheckResult {
            name: "axis-regularity-mms-adjacent-cell-bounded".into(),
            description: "Finest-level max relative error at axis-adjacent cell r_m = dr/2 (must be finite, monotone decreasing, and < 0.05)".into(),
            value: axis_finest,
            threshold: 0.05,
            pass: axis_mono && axis_finest.is_finite() && axis_finest < 0.05,
        });
    }

    (order_gates, exact_checks)
}

// ─── Negative Control: Drop Radial Hoop-Stress Source ────────────────────────

fn run_negative_control_no_hoop(levels: &[usize], tr: &Transport) -> NegControlResult {
    let axes = AxisymAxes::RZ_XY;
    let mut hs = Vec::new();
    let mut errs = Vec::new();
    let mut finest_rel = 0.0;

    for &n in levels {
        let mesh = make_mesh(n, n, 0.4, 1.4, 0.0, 1.0, false);
        let state = fill_state_from_fn(&mesh, &tr.gas, axes, |r, z| {
            let j = mms_annulus(r, z);
            ([j.u_r.val, j.u_z.val, j.u_t.val], j.temp.val)
        });
        let mut ws = AxisymViscousWorkspace::default();
        populate_axisym_workspace(&mesh, &state.u, None, &tr.gas, &tr.visc, tr.pr, axes, SolidWallThermal::Adiabatic, &mut ws);

        let mut vol_sum = 0.0;
        let mut err_sq = 0.0;
        let mut ref_sq = 0.0;
        for iz in 1..(n - 1) {
            let dz = ws.face_z[iz + 1] - ws.face_z[iz];
            for ir in 1..(n - 1) {
                let r_lo = ws.face_r[ir];
                let r_hi = ws.face_r[ir + 1];
                let r_m = 0.5 * (r_lo + r_hi);
                let dr = r_hi - r_lo;
                let z_m = 0.5 * (ws.face_z[iz] + ws.face_z[iz + 1]);
                let c = axisym_cell_contribution(
                    &mesh,
                    &ws,
                    None,
                    axes,
                    SolidWallThermal::Adiabatic,
                    ir,
                    iz,
                    0,
                );
                // Deliberately drop hoop_r (-tau_theta_theta / r).
                let corrupted = c.div_tau_r - c.hoop_r;
                let exact = continuum_rhs(r_m, &mms_annulus(r_m, z_m), tr).div_tau_r;
                let v_cyl = r_m * dr * dz;
                vol_sum += v_cyl;
                err_sq += v_cyl * (corrupted - exact).powi(2);
                ref_sq += v_cyl * exact * exact;
            }
        }
        let l2 = (err_sq / vol_sum).sqrt();
        finest_rel = l2 / (ref_sq / vol_sum).sqrt();
        hs.push(1.0 / n as f64);
        errs.push(l2);
    }

    let fitted = fit_order(&hs, &errs);
    let detected = fitted < 0.25 && finest_rel > 0.05;
    NegControlResult {
        name: "neg-no-hoop".into(),
        case: "mms-annulus-uniform-sutherland".into(),
        quantity: "div_tau_r".into(),
        fitted_order: fitted,
        finest_rel_err: finest_rel,
        detected_failure: detected,
    }
}

// ─── Main Driver ─────────────────────────────────────────────────────────────

fn main() {
    let t0 = Instant::now();
    let mut out_dir = PathBuf::from("examples/bench_axisym_viscous_mms/results");
    let mut levels: Vec<usize> = vec![16, 32, 64, 128];

    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" if i + 1 < args.len() => {
                out_dir = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--levels" if i + 1 < args.len() => {
                levels = args[i + 1]
                    .split(',')
                    .map(|s| s.trim().parse::<usize>().expect("invalid level integer"))
                    .collect();
                assert!(levels.len() >= 2, "need at least 2 levels");
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    let gas = IdealGas::air();
    let pr = Prandtl::AIR;
    let tr_suth = Transport { gas, visc: Viscosity::Sutherland, pr };
    tr_suth.assert_matches_cfd_eos();

    // Unconditional 4th-order Richardson FD self-check of field.rs.
    let sc_ann = self_check_field((0.4, 1.4), (0.0, 1.0), &mms_annulus, &tr_suth);
    let sc_axis = self_check_field((0.1, 1.0), (0.0, 1.0), &mms_axis_regular, &tr_suth);
    let self_check_worst = sc_ann.max(sc_axis);
    let self_check_pass = self_check_worst <= SELF_CHECK_TOL;

    let mut bitwise_cells = 0usize;
    let mut bitwise_ok = true;
    let mut alloc_free_ok = true;
    let mut min_stretch_seen = f64::INFINITY;
    let mut axis_linf_errs = Vec::new();

    let mms_specs = [
        MmsCaseSpec {
            name: "mms-annulus-uniform-sutherland",
            r_range: (0.4, 1.4),
            z_range: (0.0, 1.0),
            stretched: false,
            includes_axis: false,
            jet_fn: mms_annulus,
        },
        MmsCaseSpec {
            name: "mms-annulus-stretched-sutherland",
            r_range: (0.4, 1.4),
            z_range: (0.0, 1.0),
            stretched: true,
            includes_axis: false,
            jet_fn: mms_annulus,
        },
        MmsCaseSpec {
            name: "mms-axis-regular-sutherland",
            r_range: (0.0, 1.0),
            z_range: (0.0, 1.0),
            stretched: false,
            includes_axis: true,
            jet_fn: mms_axis_regular,
        },
    ];

    let mut order_gates = Vec::new();
    for spec in &mms_specs {
        let mut g = run_mms_case(
            spec,
            &levels,
            &tr_suth,
            &mut bitwise_cells,
            &mut bitwise_ok,
            &mut alloc_free_ok,
            &mut min_stretch_seen,
            &mut axis_linf_errs,
        );
        order_gates.append(&mut g);
    }

    let (mut exact_order_gates, exact_checks) =
        run_exact_cylindrical_suite(&levels, &gas, pr, &axis_linf_errs);
    order_gates.append(&mut exact_order_gates);

    let negative_control = run_negative_control_no_hoop(&levels, &tr_suth);
    let stretch_pass = min_stretch_seen >= MIN_STRETCH_RATIO;

    let order_pass_count = order_gates.iter().filter(|g| g.pass).count();
    let exact_pass_count = exact_checks.iter().filter(|c| c.pass).count();
    let extra_pass_count = [
        self_check_pass,
        bitwise_ok,
        alloc_free_ok,
        stretch_pass,
        negative_control.detected_failure,
    ]
    .into_iter()
    .filter(|&b| b)
    .count();

    let gates_passed = order_pass_count + exact_pass_count + extra_pass_count;
    let gates_total = order_gates.len() + exact_checks.len() + 5;
    let overall_pass = gates_passed == gates_total;

    let host = host_label::host_label();

    let report = GateReport {
        host,
        arch: std::env::consts::ARCH.into(),
        os: std::env::consts::OS.into(),
        levels: levels.clone(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
        self_check_worst_rel: self_check_worst,
        self_check_pass,
        bitwise_rhs_cells_checked: bitwise_cells,
        bitwise_rhs_pass: bitwise_ok,
        allocation_free_pass: alloc_free_ok,
        min_stretch_ratio: min_stretch_seen,
        stretch_pass,
        order_gates,
        exact_checks,
        negative_control,
        gates_passed,
        gates_total,
        pass: overall_pass,
    };

    fs::create_dir_all(&out_dir).expect("failed to create output directory");
    let json_path = out_dir.join("gate.json");
    fs::write(&json_path, report.to_json_pretty()).expect("failed to write gate.json");

    // Also write flat CSV for easy inspection / plotting.
    let mut csv = String::from("case,quantity,n,h,l2_abs,l2_rel,linf_abs,fitted_order,finest_pair_order,pass\n");
    for g in &report.order_gates {
        for r in &g.levels {
            csv.push_str(&format!(
                "{},{},{},{:.8e},{:.8e},{:.8e},{:.8e},{:.6},{:.6},{}\n",
                g.case,
                g.quantity,
                r.n,
                r.h,
                r.l2_abs,
                r.l2_rel,
                r.linf_abs,
                g.fitted_order,
                g.finest_pair_order,
                g.pass
            ));
        }
    }
    fs::write(out_dir.join("ladder.csv"), csv).expect("failed to write ladder.csv");

    // Print concise summary.
    println!(
        "bench_axisym_viscous_mms on {} ({}-{}) in {:.2}s",
        report.host, report.arch, report.os, report.elapsed_secs
    );
    println!(
        "  self_check={:.2e} ({})  bitwise_rhs={} ({} cells)  alloc_free={}  stretch={:.2} ({})",
        report.self_check_worst_rel,
        if report.self_check_pass { "PASS" } else { "FAIL" },
        if report.bitwise_rhs_pass { "PASS" } else { "FAIL" },
        report.bitwise_rhs_cells_checked,
        if report.allocation_free_pass { "PASS" } else { "FAIL" },
        report.min_stretch_ratio,
        if report.stretch_pass { "PASS" } else { "FAIL" },
    );
    for g in &report.order_gates {
        let finest = g.levels.last().unwrap();
        println!(
            "  [{:4}] {:34} {:16} fit={:.3} pair={:.3} finest_rel={:.2e}",
            if g.pass { "PASS" } else { "FAIL" },
            g.case,
            g.quantity,
            g.fitted_order,
            g.finest_pair_order,
            finest.l2_rel,
        );
    }
    for c in &report.exact_checks {
        println!(
            "  [{:4}] {:46} val={:.2e} <= {:.2e}",
            if c.pass { "PASS" } else { "FAIL" },
            c.name,
            c.value,
            c.threshold,
        );
    }
    println!(
        "  [{:4}] neg-no-hoop: fit={:.3} finest_rel={:.3} (expected failure detected)",
        if report.negative_control.detected_failure {
            "PASS"
        } else {
            "FAIL"
        },
        report.negative_control.fitted_order,
        report.negative_control.finest_rel_err,
    );
    println!(
        "VERDICT: {} ({}/{} gates)",
        if report.pass { "PASS" } else { "FAIL" },
        report.gates_passed,
        report.gates_total,
    );

    if !report.pass {
        std::process::exit(1);
    }
}
