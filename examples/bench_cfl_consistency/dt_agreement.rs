//! The **one cheap gate** of `bench_cfl_consistency`: `cfl_system` and
//! `cfl_generic_system` must return the same `dt` on the same uniform mesh
//! filled with the same state, at several cell aspect ratios.
//!
//! This file is a module, included by `#[path]` from **both** binaries of this
//! example, so there is exactly one definition of the gate and one copy of its
//! band:
//!
//! * `dt_gate.rs` -> `bench_cfl_dt_agreement`. Runs **only** this gate. Builds
//!   and runs on the default feature set — no `mpi_backend`, no p4est install,
//!   no steady run — in well under a second, which is what lets it be a `smoke`
//!   gate on every CI push rather than a `full` gate that a box without p4est
//!   skips.
//! * `main.rs` -> `bench_cfl_consistency`. Runs this gate and then the
//!   p4est-backed order ladder and the matched AMR-vs-uniform audit.
//!
//! # What is being gated, and why it is the whole claim
//!
//! `cfd_solver` carries two time-step systems for one formula. The structured
//! one reads per-axis spacing straight off the mesh; the generic one derives a
//! directional size from face geometry, `h_i = V / S_i` with `S_i` the cell's
//! projected area normal to axis `i`. On an axis-aligned box those are the same
//! number, so the two systems must agree to round-off at **any** aspect ratio —
//! not approximately, and not only on a cube. Before 2026-12-05 the generic
//! path used `3 (|V| + a) / V^(1/3)` instead, which is a different number even
//! on a cube, and every AMR-versus-uniform comparison in this repo was
//! therefore made at two different temporal resolutions. This gate is what
//! stops that returning.
//!
//! The derivation, the stability condition and its primary-source equation
//! numbers are in `../README.md` and in `cfd_solver::inviscid_lambda`; they are
//! not repeated here.
//!
//! # Guards
//!
//! Every case carries a **hard wall-clock cap** and a `stop_reason`. A case that
//! overruns its cap is recorded `stop_reason = "wall_clock_cap"`, the cases after
//! it are recorded `"not_run"`, and the gate is **INCOMPLETE** (exit 3) — never
//! PASS. The cap is checked after each case rather than interrupting one, which
//! is sound here because a single case is one scheduler pass over at most a few
//! thousand cells: the cap exists to stop a pathological build wedging CI, not
//! to bound a long run. The results JSON is rewritten the moment each case
//! finishes, with `"complete": false` until the last one lands, so a kill leaves
//! every case that did finish on disk.

use cfd_eos::{Eos, IdealGas};
use cfd_solver::{
    cfl_generic_system, cfl_system, directional_cell_sizes, CfdStatePlugin, IdealGasPlugin,
    SolverConfig, SolverState,
};
use cfd_state::{ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, MeshScheduleSet, StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

// ─── The band and the guard, declared here and nowhere else ──────────────────

/// Band: relative `|dt_structured - dt_generic|`, worst over all aspect ratios.
pub const DT_REL_TOL: f64 = 1.0e-13;

/// Hard per-case wall-clock cap. Each case is a pair of scheduler passes over at
/// most 2431 interior cells (5355 counting the `ng = 2` ghost layers, which the
/// generic path walks) and measures in milliseconds; 30 s is three orders of
/// magnitude of headroom, so hitting it means something is wrong, not slow.
pub const CASE_SECS_CAP: f64 = 30.0;

/// The configured CFL the probe runs at. Any value works — the gate is a
/// difference of two `dt`s computed from the same `cfl` — and 0.4 is the
/// solver's default.
pub const PROBE_CFL: f64 = 0.4;

const GAMMA: f64 = 1.4;

// ─── The probe state ─────────────────────────────────────────────────────────

/// A probe field with all three velocity components non-zero and unequal, and a
/// density/pressure variation, so every term of the directional sum is exercised
/// and the maximising cell is interior. Coordinates are normalised by the box so
/// the same field is sampled at every aspect ratio.
fn probe_state(x: Vec3, lo: Vec3, hi: Vec3) -> ConsVar {
    let eos = IdealGas {
        gamma: GAMMA,
        r_gas: 1.0,
    };
    let s = |i: usize| (x[i] - lo[i]) / (hi[i] - lo[i]);
    let tau = std::f64::consts::TAU;
    let rho = 1.0 + 0.30 * (tau * s(0)).sin() * (tau * s(1)).cos();
    let u = 0.70 + 0.25 * (tau * s(0)).cos();
    let v = -0.40 + 0.20 * (tau * s(1)).sin();
    let w = 0.25 + 0.10 * (tau * s(2)).cos();
    let p = 1.0 + 0.20 * (tau * s(2)).sin() * (tau * s(0)).cos();
    let t = p / (rho * eos.r_gas);
    eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t))
}

// ─── The aspect-ratio ladder ─────────────────────────────────────────────────

pub struct AspectCase {
    pub name: &'static str,
    pub n: [usize; 3],
    pub lo: Vec3,
    pub hi: Vec3,
}

impl AspectCase {
    pub fn spacing(&self) -> [f64; 3] {
        [
            (self.hi[0] - self.lo[0]) / self.n[0] as f64,
            (self.hi[1] - self.lo[1]) / self.n[1] as f64,
            (self.hi[2] - self.lo[2]) / self.n[2] as f64,
        ]
    }
}

/// Five cell aspect ratios `dx : dy : dz`.
///
/// Three of them are the ratios this gate is specified against — **1:1:1,
/// 1:2:4 and 1:1:16** — and two are the irregular ratios the gate was first
/// written with (1:1.76:0.37, and an extreme 1:0.011:58 spanning four orders of
/// magnitude between the thinnest and the thickest axis). The irregular pair is
/// kept, not replaced: dropping them to match the specification exactly would
/// have *reduced* the coverage of a gate that already passed.
///
/// Every extent and cell count here is deliberately **non-dyadic** — 0.9/12,
/// 2.3/17, 1.1/15, 0.7/13, 37/7 and so on. An earlier draft used powers of two,
/// and the generic path's `h_i = V / S_i` then came out *bitwise* equal to
/// `dx_i`, because every product and quotient was exact in binary. That is a
/// true result but a vacuous test: it would pass even if the two formulas
/// disagreed at the ulp level on real geometry. With these spacings `V / S_i`
/// genuinely rounds, which the reported `h`-vs-`spacing()` diagnostic confirms
/// (1–2 ulp, not 0).
///
/// Note on 1:2:4 and 1:1:16: the ratios are **nominal**, not bit-exact. The
/// extents are written as the exact rationals that put `dy/dx` at 2 and `dz/dx`
/// at 4 (resp. 1 and 16) in the reals — e.g. `Ly = 19.8/15` over `ny = 9`
/// against `Lx = 1.1` over `nx = 15` — and each division then rounds
/// independently, so the realised ratio is 2 and 4 to within an ulp. That is
/// the point: the gate must hold on geometry that rounds, and a ratio forced to
/// be bit-exact would have to be built from dyadic extents, which is the
/// vacuous case above.
pub fn aspect_cases() -> Vec<AspectCase> {
    vec![
        // dx = 0.9/12.
        AspectCase {
            name: "1:1:1",
            n: [12, 12, 12],
            lo: [0.0; 3],
            hi: [0.9, 0.9, 0.9],
        },
        // dx = 1.1/15; Ly = 2 dx * 9 = 19.8/15; Lz = 4 dx * 7 = 30.8/15.
        AspectCase {
            name: "1:2:4",
            n: [15, 9, 7],
            lo: [0.0; 3],
            hi: [1.1, 19.8 / 15.0, 30.8 / 15.0],
        },
        // dx = 0.7/13; Ly = dx * 11 = 7.7/13; Lz = 16 dx * 5 = 56.0/13.
        AspectCase {
            name: "1:1:16",
            n: [13, 11, 5],
            lo: [0.0; 3],
            hi: [0.7, 7.7 / 13.0, 56.0 / 13.0],
        },
        AspectCase {
            name: "1:1.76:0.37",
            n: [13, 17, 11],
            lo: [0.0; 3],
            hi: [1.0, 2.3, 0.31],
        },
        AspectCase {
            name: "1:0.011:58",
            n: [11, 13, 7],
            lo: [0.0; 3],
            hi: [1.0, 0.013, 37.0],
        },
    ]
}

fn mesh_config(case: &AspectCase) -> UniformMeshConfig {
    UniformMeshConfig {
        nx: case.n[0],
        ny: case.n[1],
        nz: case.n[2],
        ng: 2,
        bounds_lo: case.lo,
        bounds_hi: case.hi,
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// Build a `UniformMesh` app carrying nothing but the chosen CFL system, run one
/// scheduler pass, and read the resulting `dt`.
fn uniform_dt(case: &AspectCase, generic: bool) -> f64 {
    let mesh = mesh_config(case);
    let (lo, hi) = (case.lo, case.hi);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |x: Vec3| probe_state(x, lo, hi)))
        .add_plugins(IdealGasPlugin);
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig {
        cfl: PROBE_CFL,
        fixed_dt: None,
        viscous: false,
    });
    if generic {
        app.add_update_system(cfl_generic_system::<UniformMesh>, MeshScheduleSet::Setup);
    } else {
        app.add_update_system(cfl_system::<UniformMesh>, MeshScheduleSet::Setup);
    }
    app.prepare();
    app.run();
    let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
    dt
}

/// Diagnostic (reported, not gated): the worst relative error of the
/// face-geometry directional size `h_i = V / S_i` against the mesh's own
/// `spacing(i, ..)`, over every interior cell.
fn directional_size_error(case: &AspectCase) -> f64 {
    let cfg = mesh_config(case);
    let mesh = UniformMesh::from_config(&cfg);
    let h = directional_cell_sizes(&mesh);
    let [ni, nj, nk] = mesh.dims();
    let mut worst = 0.0f64;
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                let c = mesh.idx(i, j, k);
                let want = [mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k)];
                for a in 0..3 {
                    worst = worst.max(((h[c][a] - want[a]) / want[a]).abs());
                }
            }
        }
    }
    worst
}

// ─── Results ────────────────────────────────────────────────────────────────

pub struct CaseResult {
    pub name: &'static str,
    pub n: [usize; 3],
    pub spacing: [f64; 3],
    pub dt_structured: f64,
    pub dt_generic: f64,
    pub rel_diff: f64,
    pub h_vs_spacing_rel: f64,
    pub wall_secs: f64,
    /// `"complete"`, `"wall_clock_cap"` or `"not_run"`.
    pub stop_reason: &'static str,
}

pub struct Gate {
    pub cases: Vec<CaseResult>,
    pub worst_rel_diff: f64,
    /// Every declared case ran inside its cap.
    pub complete: bool,
    /// `complete` **and** inside the band. An incomplete gate never passes.
    pub pass: bool,
}

impl Gate {
    /// 0 = PASS, 1 = FAIL (ran, outside the band), 3 = INCOMPLETE (a cap was hit).
    pub fn exit_code(&self) -> i32 {
        if !self.complete {
            3
        } else if self.pass {
            0
        } else {
            1
        }
    }

    pub fn verdict(&self) -> &'static str {
        match self.exit_code() {
            0 => "PASS",
            1 => "FAIL",
            _ => "INCOMPLETE",
        }
    }
}

fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.17e}")
    } else {
        "null".into()
    }
}

/// The `gate1_dt_consistency` object, indented to sit inside a larger document.
pub fn gate_json_block(g: &Gate) -> String {
    let mut j = String::new();
    j.push_str("    \"cases\": [\n");
    for (i, c) in g.cases.iter().enumerate() {
        let _ = writeln!(
            j,
            "      {{\"aspect\": \"{}\", \"n\": [{}, {}, {}], \"dx\": [{}, {}, {}], \
             \"dt_structured\": {}, \"dt_generic\": {}, \"rel_diff\": {}, \
             \"h_vs_spacing_rel\": {}, \"wall_secs\": {}, \"stop_reason\": \"{}\"}}{}",
            c.name,
            c.n[0],
            c.n[1],
            c.n[2],
            json_f64(c.spacing[0]),
            json_f64(c.spacing[1]),
            json_f64(c.spacing[2]),
            json_f64(c.dt_structured),
            json_f64(c.dt_generic),
            json_f64(c.rel_diff),
            json_f64(c.h_vs_spacing_rel),
            json_f64(c.wall_secs),
            c.stop_reason,
            if i + 1 == g.cases.len() { "" } else { "," }
        );
    }
    let _ = write!(
        j,
        "    ],\n    \"worst_rel_diff\": {},\n    \"case_secs_cap\": {},\n    \
         \"complete\": {},\n    \"pass\": {}\n",
        json_f64(g.worst_rel_diff),
        json_f64(CASE_SECS_CAP),
        g.complete,
        g.pass
    );
    j
}

/// The standalone document `bench_cfl_dt_agreement` writes.
pub fn standalone_json(g: &Gate) -> String {
    let mut j = String::new();
    j.push_str("{\n");
    let _ = writeln!(j, "  \"gate\": \"cfl_consistency_dt_agreement\",");
    let _ = writeln!(j, "  \"dt_rel_tol\": {},", json_f64(DT_REL_TOL));
    let _ = writeln!(j, "  \"probe_cfl\": {PROBE_CFL},");
    j.push_str("  \"gate1_dt_consistency\": {\n");
    j.push_str(&gate_json_block(g));
    j.push_str("  },\n");
    let _ = write!(j, "  \"pass\": {}\n}}\n", g.pass);
    j
}

fn write_atomic(out_path: &Path, body: &str) {
    if let Some(dir) = out_path.parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    if let Err(e) = std::fs::write(out_path, body) {
        eprintln!("could not write {}: {e}", out_path.display());
    }
}

/// Run every aspect case, printing a row and (if `out_path` is given) rewriting
/// the whole JSON document the moment each case finishes.
pub fn run(out_path: Option<&Path>) -> Gate {
    println!(
        "  band declared in dt_agreement.rs: relative |dt_struct - dt_generic| <= {DT_REL_TOL:.1e}; \
         per-case wall-clock cap {CASE_SECS_CAP:.0} s"
    );
    println!(
        "  aspect(dx:dy:dz)   (dx, dy, dz)                              dt_structured      \
         dt_generic         rel.diff    h-vs-spacing  secs   stop_reason"
    );

    let declared = aspect_cases();
    let mut cases: Vec<CaseResult> = Vec::new();
    let mut worst = 0.0f64;
    let mut capped = false;

    for (idx, case) in declared.iter().enumerate() {
        if capped {
            cases.push(CaseResult {
                name: case.name,
                n: case.n,
                spacing: case.spacing(),
                dt_structured: f64::NAN,
                dt_generic: f64::NAN,
                rel_diff: f64::NAN,
                h_vs_spacing_rel: f64::NAN,
                wall_secs: 0.0,
                stop_reason: "not_run",
            });
            println!("  {:<17}  NOT RUN (an earlier case hit its cap)", case.name);
            continue;
        }

        let t0 = Instant::now();
        let ds = uniform_dt(case, false);
        let dg = uniform_dt(case, true);
        let herr = directional_size_error(case);
        let secs = t0.elapsed().as_secs_f64();

        let rel = ((ds - dg) / ds).abs();
        let stop_reason = if secs > CASE_SECS_CAP {
            capped = true;
            "wall_clock_cap"
        } else {
            worst = worst.max(rel);
            "complete"
        };
        let sp = case.spacing();
        println!(
            "  {:<17}  ({:.9e}, {:.9e}, {:.9e})  {:.12e}  {:.12e}  {:.3e}   {:.3e}     {:.3}  {}",
            case.name, sp[0], sp[1], sp[2], ds, dg, rel, herr, secs, stop_reason
        );
        cases.push(CaseResult {
            name: case.name,
            n: case.n,
            spacing: sp,
            dt_structured: ds,
            dt_generic: dg,
            rel_diff: rel,
            h_vs_spacing_rel: herr,
            wall_secs: secs,
            stop_reason,
        });

        // One JSON per case, the moment it finishes: everything measured so far
        // is on disk before the next case starts.
        if let Some(p) = out_path {
            let partial = Gate {
                cases: std::mem::take(&mut cases),
                worst_rel_diff: worst,
                complete: !capped && idx + 1 == declared.len(),
                pass: !capped && idx + 1 == declared.len() && worst <= DT_REL_TOL,
            };
            write_atomic(p, &standalone_json(&partial));
            cases = partial.cases;
        }
    }

    let complete = !capped && cases.iter().all(|c| c.stop_reason == "complete");
    let gate = Gate {
        cases,
        worst_rel_diff: worst,
        complete,
        pass: complete && worst <= DT_REL_TOL,
    };
    println!(
        "  worst relative dt difference {:.3e} (band <= {DT_REL_TOL:.1e}), {} of {} cases complete \
         -> {}",
        gate.worst_rel_diff,
        gate.cases.iter().filter(|c| c.stop_reason == "complete").count(),
        gate.cases.len(),
        gate.verdict()
    );
    if let Some(p) = out_path {
        write_atomic(p, &standalone_json(&gate));
        println!("  wrote {}", p.display());
    }
    gate
}
