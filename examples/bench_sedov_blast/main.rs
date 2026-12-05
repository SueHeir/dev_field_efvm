//! 2-D cylindrical Sedov-Taylor point explosion on a Cartesian grid.
//!
//! The analytic strong-shock gate this repo was missing. `bench_blast_waves`
//! compares against figure-digitized simulation output; `sod_shock_tube` and the
//! Riemann suite are 1-D planar. This is the first case here measured against an
//! *exact self-similar* solution of a multi-dimensional strong shock.
//!
//! Problem, taken whole from the primary source — J. R. Kamm & F. X. Timmes,
//! "On Efficient Generation of Numerically Robust Sedov Solutions",
//! LA-UR-07-2849, Los Alamos National Laboratory (2007), their section 4.1
//! "uniform density test cases", cylindrical row of Tables 4 and 5:
//!
//!   j = 2 (cylindrical), omega = 0, gamma = 1.4, rho0 = 1, Eblast = 0.311357
//!   => shock at r2 = 0.750000 at t = 1.0 s,  rho2 = 6, u2 = 0.3125, p2 = 0.117188
//!
//! The exact solution is NOT recomputed here. `sedov_exact.py` implements the
//! paper's eqs. 12-18, 30-38 and 54-57, verifies itself against its Tables 2, 4
//! and 5, and commits the tabulated result under `reference/`. This binary reads
//! that table. One run = one case = one JSON file, written as it finishes.
//!
//! Usage (see README.md for the matrix and the bands):
//!
//!   cargo run --release --bin bench_sedov_blast -- \
//!       --label hllc_n400 --n 400 --mesh uniform --flux hllc1 --rdep-cells 4 \
//!       --out examples/bench_sedov_blast/out/hllc_n400.json

use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdCorePlugin, CfdStatePlugin, FastFluxPlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin,
    MusclPlugin, SlopeLimiter, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_amr::{ForestConfig, ForestMesh};
use field_core::{
    CommPlugin, FieldDefaultPlugins, FieldRegistry, FieldRegistryPlugin, FvMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;

// ── the problem definition, from Kamm & Timmes section 4.1 ──────────────────
const GAMMA: f64 = 1.4;
const R_GAS: f64 = 1.0; // temperature is a pure diagnostic here
const RHO0: f64 = 1.0;
/// Blast energy *per unit length* (this is a cylindrical, i.e. 2-D, problem).
const EBLAST_2D: f64 = 0.311357;
/// Domain half-width. Kamm & Timmes tabulate this case on [0, 1.2]; the square
/// [-1.2, 1.2]^2 is the smallest reflecting box that holds their whole window
/// and keeps the shock (r <= 0.75) off the walls for the entire run.
const HALF: f64 = 1.2;
/// Ambient pressure. The exact solution assumes P0 -> 0 (eqs. 69-73); a finite
/// floor is needed for a positive sound speed. 1e-6 puts the shock at Mach ~320
/// and contributes 4.6e-5 of Eblast as ambient internal energy.
const P_AMBIENT: f64 = 1.0e-6;

/// Radial bins for the profile gate: 120 equal bins on [0, 1.2], exactly the
/// 120 zones Kamm & Timmes section 4.1 prescribes for this case.
const N_BINS: usize = 120;
const R_BIN_MAX: f64 = 1.2;
/// Angular sectors for the shock-radius / azimuthal-symmetry gate.
const N_SECTORS: usize = 64;
/// Shock locator: the radius of a fixed iso-density contour, compared against
/// the exact solution's radius for the SAME contour. A threshold near
/// rho2 = 6 is unreachable on a coarse grid -- the exact density falls from 6 to
/// 3 within 5.5% of the radius (Kamm & Timmes Table 2), about one cell at
/// n = 100 -- so it would make a useless gate. rho = 2 is the gated contour;
/// rho = 4 is reported wherever the scheme resolves it. Both declared before
/// any production run; see README "The shock locator".
const RHO_CONTOURS: [f64; 2] = [2.0, 4.0];
const N_CONTOURS: usize = 2;
/// GATED shock locator: the mass-weighted front radius. Per sector,
///
///     R_front = sum (rho_s - rho0) r_s^2 / sum (rho_s - rho0) r_s
///
/// over the shells whose volume-averaged density exceeds `RHO_EXCESS_FLOOR`,
/// compared against the exact solution's own value of the same functional,
/// `lambda_front * r2(t)` with `lambda_front = 0.9564396028` (computed by
/// `sedov_exact.py` from Kamm & Timmes' g(lambda); see its CHECK 7).
///
/// This replaces the iso-density contour as the gated locator. The contour is a
/// level set, not a front: the outermost crossing of `rho = 2` in a numerical
/// solution sits at the outer edge of the capture, just ahead of `r2`, while the
/// exact `rho = 2` contour sits at `0.9061 r2`, so their difference converges to
/// `1/0.9061 - 1 = +10.4%` rather than to zero. That is a defect in the gate,
/// measured by this benchmark against itself; the contour stays in the JSON as a
/// reported diagnostic so the measurement remains reproducible.
///
/// The first moment of the swept-up mass does converge, because the scheme is
/// conservative: the total excess mass in the shell is pinned whatever the flux
/// function does to the front's shape, and a capture O(h) wide can displace that
/// mass' first moment by at most O(h). The floor excludes the weak precursor the
/// finite ambient pressure leaves out to the domain edge; raising it from `rho0`
/// to `1.1 rho0` moves the exact `lambda_front` by 2.2e-4, so the gate does not
/// depend on it. Declared, with its band, before any production case was rerun.
const RHO_EXCESS_FLOOR: f64 = 1.1;
/// Gate times. r2 = 0.75*sqrt(t) for this case.
const GATE_TIMES: [f64; 4] = [0.25, 0.50, 0.75, 1.00];
/// L1 window for the gated profile error: inside is the origin singularity and
/// the energy-deposition region, neither of which any finite-volume scheme can
/// represent. Declared before any run; the ungated [0, 1.2] figure is also reported.
const L1_LO: f64 = 0.10;
const L1_HI: f64 = 1.00;

// ── CLI ─────────────────────────────────────────────────────────────────────
#[derive(Clone, Copy, PartialEq, Eq)]
enum MeshKind {
    /// `UniformMesh` + the `StructuredMesh` fast flux path (`SolverPlugin`).
    Uniform,
    /// `UniformMesh` + the generic `FvMesh` path (`CfdCorePlugin`) — the AMR-off
    /// control, numerically identical in path to the forest run.
    UniformGeneric,
    /// `field_amr::ForestMesh`, one level of static refinement.
    Amr,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FluxKind {
    Hllc1,
    MusclHllcRk3,
}

struct Args {
    label: String,
    /// In-plane cells per side at the *finest* level.
    n: usize,
    mesh: MeshKind,
    flux: FluxKind,
    /// Deposition radius in finest cell widths (mutually exclusive with rdep_abs).
    rdep_cells: f64,
    /// Deposition radius as an absolute length (overrides rdep_cells when set).
    rdep_abs: Option<f64>,
    /// Radius inside which base cells are refined (AMR only).
    amr_radius: f64,
    cfl: f64,
    t_end: f64,
    max_secs: f64,
    out: PathBuf,
    reference: PathBuf,
}

fn parse_args() -> Args {
    let mut a = Args {
        label: "case".into(),
        n: 200,
        mesh: MeshKind::Uniform,
        flux: FluxKind::Hllc1,
        rdep_cells: 4.0,
        rdep_abs: None,
        amr_radius: 0.85,
        cfl: 0.40,
        t_end: 1.0,
        max_secs: 3600.0,
        out: PathBuf::from("examples/bench_sedov_blast/out/case.json"),
        reference: PathBuf::from(
            "examples/bench_sedov_blast/reference/sedov_cylindrical_gamma1.4_bins.csv",
        ),
    };
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        let k = argv[i].as_str();
        let mut val = || {
            i += 1;
            argv.get(i)
                .cloned()
                .unwrap_or_else(|| panic!("{k} needs a value"))
        };
        match k {
            "--label" => a.label = val(),
            "--n" => a.n = val().parse().expect("--n"),
            "--mesh" => {
                a.mesh = match val().as_str() {
                    "uniform" => MeshKind::Uniform,
                    "uniform-generic" => MeshKind::UniformGeneric,
                    "amr" => MeshKind::Amr,
                    other => panic!("--mesh must be uniform|uniform-generic|amr, got {other}"),
                }
            }
            "--flux" => {
                a.flux = match val().as_str() {
                    "hllc1" => FluxKind::Hllc1,
                    "muscl_hllc_rk3" => FluxKind::MusclHllcRk3,
                    other => panic!("--flux must be hllc1|muscl_hllc_rk3, got {other}"),
                }
            }
            "--rdep-cells" => a.rdep_cells = val().parse().expect("--rdep-cells"),
            "--rdep-abs" => a.rdep_abs = Some(val().parse().expect("--rdep-abs")),
            "--amr-radius" => a.amr_radius = val().parse().expect("--amr-radius"),
            "--cfl" => a.cfl = val().parse().expect("--cfl"),
            "--t-end" => a.t_end = val().parse().expect("--t-end"),
            "--max-secs" => a.max_secs = val().parse().expect("--max-secs"),
            "--out" => a.out = PathBuf::from(val()),
            "--reference" => a.reference = PathBuf::from(val()),
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    if a.mesh == MeshKind::Amr && a.flux == FluxKind::MusclHllcRk3 {
        panic!("MUSCL needs StructuredMesh slopes; it cannot run on the forest mesh");
    }
    if a.mesh != MeshKind::Uniform && a.flux == FluxKind::MusclHllcRk3 {
        panic!("--flux muscl_hllc_rk3 requires --mesh uniform (the structured path)");
    }
    a
}

// ── the committed exact solution ────────────────────────────────────────────
struct ExactBins {
    /// `[gate_time_index][bin]` -> (rho, u, p); NaN-free, exact, ahead of the
    /// shock it is the undisturbed cold ambient (rho0, 0, 0).
    rho: Vec<Vec<f64>>,
    u: Vec<Vec<f64>>,
    p: Vec<Vec<f64>>,
    r: Vec<f64>,
    r2: Vec<f64>,
    /// `[gate_time_index][contour]` -> exact radius of that iso-density contour.
    r_contour: Vec<[f64; N_CONTOURS]>,
    /// `[gate_time_index]` -> exact mass-weighted front radius, `lambda_front * r2`.
    r_front_mw: Vec<f64>,
}

fn read_exact(path: &PathBuf) -> ExactBins {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read exact-solution table {}: {e}", path.display()));
    let mut e = ExactBins {
        rho: vec![vec![f64::NAN; N_BINS]; GATE_TIMES.len()],
        u: vec![vec![f64::NAN; N_BINS]; GATE_TIMES.len()],
        p: vec![vec![f64::NAN; N_BINS]; GATE_TIMES.len()],
        r: vec![f64::NAN; N_BINS],
        r2: vec![f64::NAN; GATE_TIMES.len()],
        r_contour: vec![[f64::NAN; N_CONTOURS]; GATE_TIMES.len()],
        r_front_mw: vec![f64::NAN; GATE_TIMES.len()],
    };
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("\"#") || line.starts_with('t') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 13 + N_CONTOURS {
            continue;
        }
        let t: f64 = f[0].parse().expect("t");
        let Some(ti) = GATE_TIMES.iter().position(|g| (g - t).abs() < 1e-9) else {
            continue;
        };
        let b: usize = f[2].parse().expect("bin");
        assert!(b < N_BINS, "bin index {b} out of range in the exact table");
        e.r2[ti] = f[1].parse().expect("r2");
        e.r[b] = f[3].parse().expect("r");
        e.rho[ti][b] = f[9].parse().expect("rho");
        e.u[ti][b] = f[10].parse().expect("u");
        e.p[ti][b] = f[11].parse().expect("p");
        for k in 0..N_CONTOURS {
            e.r_contour[ti][k] = f[12 + k].parse().expect("r_contour");
        }
        e.r_front_mw[ti] = f[12 + N_CONTOURS].parse().expect("r_front_mw");
    }
    for (ti, t_gate) in GATE_TIMES.iter().enumerate() {
        for b in 0..N_BINS {
            assert!(
                e.rho[ti][b].is_finite() && e.p[ti][b].is_finite(),
                "exact table is missing t={t_gate} bin={b}",
            );
        }
        assert!(
            e.r2[ti].is_finite(),
            "exact table is missing r2 for t={t_gate}"
        );
        assert!(
            e.r_contour[ti].iter().all(|v| v.is_finite()),
            "exact table is missing the contour radii for t={t_gate}",
        );
        assert!(
            e.r_front_mw[ti].is_finite(),
            "exact table is missing the mass-weighted front radius for t={} -- \
             regenerate reference/ with `python3 sedov_exact.py`",
            GATE_TIMES[ti]
        );
    }
    e
}

// ── per-step scan and per-gate-time snapshot ────────────────────────────────
#[derive(Clone)]
struct Violation {
    step: u64,
    time: f64,
    x: f64,
    y: f64,
    rho: f64,
    p: f64,
}

#[derive(Default, Clone)]
struct Snapshot {
    time: f64,
    /// Completed time steps at this snapshot. The conservation band (G5) is
    /// per step, so it needs the step count at every gate time, not only at
    /// the end of the run.
    steps: u64,
    /// Volume-weighted bin means; `count` counts contributing cells.
    bin_rho: Vec<f64>,
    bin_p: Vec<f64>,
    bin_ur: Vec<f64>,
    bin_vol: Vec<f64>,
    /// `[contour][sector]` shock radius (NaN where there is no crossing).
    ray_r: Vec<Vec<f64>>,
    /// `[sector]` mass-weighted front radius (NaN where the sector holds no
    /// shell above the excess floor at all).
    front_r: Vec<f64>,
    energy_2d: f64,
    /// The same total energy, accumulated with Neumaier compensated summation
    /// instead of the naive sequential sum `energy_2d` uses. **Reported, not
    /// gated** -- it is the control that separates round-off in the diagnostic
    /// reduction from round-off in the solver update (README section 3, G5).
    energy_2d_comp: f64,
    mass_2d: f64,
    /// The same total mass, accumulated with Neumaier compensated summation.
    /// Reported, not gated, for the same reason as `energy_2d_comp`: the mass
    /// drift is the *other* conserved-total reduction this example runs, and it
    /// is a second, independent measurement of the diagnostic's own summation
    /// error on exactly the same cell volumes.
    mass_2d_comp: f64,
}

/// Neumaier compensated summation (Neumaier 1974; the Kahan--Babuska variant
/// that is also correct when the incoming term is larger than the running sum).
///
/// Both conserved-total reductions in [`scan`] run one of these *alongside*
/// their naive sequential accumulator, over the same terms in the same order.
/// The naive accumulators are what G5 and the mass drift are declared against
/// and are left untouched; this is the control that says how much of a reported
/// drift is the diagnostic's own round-off rather than the solver's.
#[derive(Default, Clone, Copy)]
struct Neumaier {
    sum: f64,
    err: f64,
}

impl Neumaier {
    fn add(&mut self, term: f64) {
        let t = self.sum + term;
        if self.sum.abs() >= term.abs() {
            self.err += (self.sum - t) + term;
        } else {
            self.err += (term - t) + self.sum;
        }
        self.sum = t;
    }

    fn total(&self) -> f64 {
        self.sum + self.err
    }
}

/// `(cell index, rho, p, x, y)` of the first non-physical cell a scan met.
type BadCell = (usize, f64, f64, f64, f64);

/// One [`scan`] result: `(min rho, min p, first bad cell, optional snapshot)`.
type ScanResult = (f64, f64, Option<BadCell>, Option<Snapshot>);

/// One pass over the owned cells: positivity, conserved totals, radial bins and
/// the (sector, shell) density field the shock locator needs.
#[allow(clippy::too_many_arguments)]
fn scan<M: FvMesh>(
    mesh: &M,
    state: &CfdState,
    gas: &IdealGas,
    lz: f64,
    h_fine: f64,
    want_snapshot: bool,
) -> ScanResult {
    let mut min_rho = f64::INFINITY;
    let mut min_p = f64::INFINITY;
    let mut bad: Option<BadCell> = None;
    let mut energy = 0.0f64;
    let mut mass = 0.0f64;
    // Neumaier compensated sums of the same terms, in the same order.
    let mut energy_c = Neumaier::default();
    let mut mass_c = Neumaier::default();

    let n_shell = (R_BIN_MAX / h_fine).ceil() as usize + 1;
    let mut sec_rho = vec![
        0.0f64;
        if want_snapshot {
            N_SECTORS * n_shell
        } else {
            0
        }
    ];
    let mut sec_vol = vec![
        0.0f64;
        if want_snapshot {
            N_SECTORS * n_shell
        } else {
            0
        }
    ];
    let mut snap = if want_snapshot {
        Some(Snapshot {
            bin_rho: vec![0.0; N_BINS],
            bin_p: vec![0.0; N_BINS],
            bin_ur: vec![0.0; N_BINS],
            bin_vol: vec![0.0; N_BINS],
            ray_r: vec![vec![f64::NAN; N_SECTORS]; N_CONTOURS],
            front_r: vec![f64::NAN; N_SECTORS],
            ..Default::default()
        })
    } else {
        None
    };
    let dr_bin = R_BIN_MAX / N_BINS as f64;

    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = &state.u[c];
        let vol = mesh.cell_volume(c);
        let p = gas.pressure(u);
        if u.rho < min_rho {
            min_rho = u.rho;
        }
        if p < min_p {
            min_p = p;
        }
        if bad.is_none() && (!(u.rho > 0.0) || !(p > 0.0)) {
            let cc = mesh.cell_centroid(c);
            bad = Some((c, cc[0], cc[1], u.rho, p));
        }
        let e_term = u.rho_e * vol;
        energy += e_term;
        energy_c.add(e_term);
        let m_term = u.rho * vol;
        mass += m_term;
        mass_c.add(m_term);

        if let Some(s) = snap.as_mut() {
            let cc = mesh.cell_centroid(c);
            let (x, y) = (cc[0], cc[1]);
            let r = (x * x + y * y).sqrt();
            if r < R_BIN_MAX {
                let b = ((r / dr_bin) as usize).min(N_BINS - 1);
                let ur = if u.rho > 0.0 && r > 0.0 {
                    (u.rho_u * x + u.rho_v * y) / (u.rho * r)
                } else {
                    0.0
                };
                s.bin_rho[b] += u.rho * vol;
                s.bin_p[b] += p * vol;
                s.bin_ur[b] += ur * vol;
                s.bin_vol[b] += vol;
                let mut th = y.atan2(x);
                if th < 0.0 {
                    th += std::f64::consts::TAU;
                }
                let k =
                    (((th / std::f64::consts::TAU) * N_SECTORS as f64) as usize).min(N_SECTORS - 1);
                let sh = ((r / h_fine) as usize).min(n_shell - 1);
                sec_rho[k * n_shell + sh] += u.rho * vol;
                sec_vol[k * n_shell + sh] += vol;
            }
        }
    }

    if let Some(s) = snap.as_mut() {
        s.energy_2d = energy / lz;
        s.energy_2d_comp = energy_c.total() / lz;
        s.mass_2d = mass / lz;
        s.mass_2d_comp = mass_c.total() / lz;
        for b in 0..N_BINS {
            if s.bin_vol[b] > 0.0 {
                s.bin_rho[b] /= s.bin_vol[b];
                s.bin_p[b] /= s.bin_vol[b];
                s.bin_ur[b] /= s.bin_vol[b];
            } else {
                s.bin_rho[b] = f64::NAN;
                s.bin_p[b] = f64::NAN;
                s.bin_ur[b] = f64::NAN;
            }
        }
        // Per sector and per contour: the OUTERMOST crossing of the contour
        // density between two adjacent populated shells, linearly interpolated
        // in r. Shell width = one finest cell, so the locator's own resolution
        // floor is h_fine.
        for k in 0..N_SECTORS {
            let row: Vec<(f64, f64)> = (0..n_shell)
                .filter(|&sh| sec_vol[k * n_shell + sh] > 0.0)
                .map(|sh| {
                    (
                        (sh as f64 + 0.5) * h_fine,
                        sec_rho[k * n_shell + sh] / sec_vol[k * n_shell + sh],
                    )
                })
                .collect();
            for (ci, thr) in RHO_CONTOURS.iter().enumerate() {
                let mut found = f64::NAN;
                for w in (0..row.len().saturating_sub(1)).rev() {
                    let (r_in, rho_in) = row[w];
                    let (r_out, rho_out) = row[w + 1];
                    if rho_in >= *thr && rho_out < *thr {
                        found = r_in + (r_out - r_in) * (thr - rho_in) / (rho_out - rho_in);
                        break;
                    }
                }
                s.ray_r[ci][k] = found;
            }

            // The GATED locator: first moment in r of the density excess over
            // the shells above the floor. `w = (rho - rho0) * r` is the 2-D area
            // weight for this sector (dA = dtheta * r dr), so the quotient is the
            // mass-weighted mean radius of the swept-up shell. No data-dependent
            // window: every shell above the floor contributes, and the exact
            // counterpart integrates the same functional over the same floor.
            let mut num = 0.0f64;
            let mut den = 0.0f64;
            for &(r_s, rho_s) in &row {
                if rho_s < RHO_EXCESS_FLOOR {
                    continue;
                }
                let w = (rho_s - RHO0) * r_s;
                num += w * r_s;
                den += w;
            }
            s.front_r[k] = if den > 0.0 { num / den } else { f64::NAN };
        }
    }
    (min_rho, min_p, bad, snap)
}

/// CFL-limited step from the current state. 2-D sum form over the owned cells,
/// with the cell length taken as `cell_volume^(1/3)` so one expression serves
/// both the uniform mesh (cubic cells) and the forest's two levels.
fn cfl_dt<M: FvMesh>(mesh: &M, state: &CfdState, gas: &IdealGas, cfl: f64) -> f64 {
    let mut lambda = 0.0f64;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = &state.u[c];
        if !(u.rho > 0.0) {
            continue;
        }
        let a = gas.sound_speed(u);
        if !a.is_finite() {
            continue;
        }
        let v = u.velocity();
        let h = mesh.cell_volume(c).cbrt();
        lambda = lambda.max(((v[0].abs() + a) + (v[1].abs() + a)) / h);
    }
    if lambda > 0.0 {
        cfl / lambda
    } else {
        f64::INFINITY
    }
}

// ── energy deposition ──────────────────────────────────────────────────────
/// Flag the deposition cells, measure their total volume exactly, then set the
/// pressure so the deposited internal energy above ambient is exactly
/// `EBLAST_2D * lz`. Returns (deposited volume, cell count, p_dep).
fn deposit<M: FvMesh>(
    mesh: &M,
    state: &mut CfdState,
    gas: &IdealGas,
    r_dep: f64,
    lz: f64,
) -> (f64, usize, f64) {
    let ambient = gas.prim_to_cons(&PrimVar::new(
        RHO0,
        0.0,
        0.0,
        0.0,
        P_AMBIENT,
        P_AMBIENT / (RHO0 * R_GAS),
    ));
    for c in 0..mesh.n_cells_total() {
        state.u[c] = ambient;
    }
    let inside = |c: usize| {
        let cc = mesh.cell_centroid(c);
        cc[0] * cc[0] + cc[1] * cc[1] < r_dep * r_dep
    };
    let mut v_dep = 0.0f64;
    let mut n_dep = 0usize;
    for c in 0..mesh.n_cells_total() {
        if mesh.is_local_cell(c) && inside(c) {
            v_dep += mesh.cell_volume(c);
            n_dep += 1;
        }
    }
    assert!(
        n_dep > 0,
        "deposition radius {r_dep} contains no cell centroid"
    );
    let p_dep = P_AMBIENT + (GAMMA - 1.0) * (EBLAST_2D * lz) / v_dep;
    // Ghost cells are overwritten by the boundary/halo pass; setting them too
    // keeps the pre-`run` state self-consistent for the step-0 scan.
    for c in 0..mesh.n_cells_total() {
        if inside(c) {
            state.u[c] = gas.prim_to_cons(&PrimVar::new(
                RHO0,
                0.0,
                0.0,
                0.0,
                p_dep,
                p_dep / (RHO0 * R_GAS),
            ));
        }
    }
    (v_dep, n_dep, p_dep)
}

// ── a ForestMesh as a GRASS "mesh" capability ──────────────────────────────
struct ForestMeshPlugin(ForestConfig);
impl grass_app::Plugin for ForestMeshPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(ForestMesh::from_config(&self.0));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh"]
    }
}

// ── the driver ─────────────────────────────────────────────────────────────
struct CaseOut {
    snaps: Vec<Snapshot>,
    e0_2d: f64,
    e0_2d_comp: f64,
    m0_2d: f64,
    m0_2d_comp: f64,
    min_rho: f64,
    min_p: f64,
    violation: Option<Violation>,
    steps: u64,
    t_final: f64,
    wall_s: f64,
    n_cells_total: usize,
    n_cells_fine: usize,
    n_cells_coarse: usize,
    v_dep: f64,
    n_dep: usize,
    p_dep: f64,
    timed_out: bool,
}

fn drive<M>(mut app: App, a: &Args, gas: IdealGas, lz: f64, h_fine: f64, n_sub: usize) -> CaseOut
where
    M: FvMesh + Send + Sync + 'static,
{
    app.prepare();

    let r_dep = a.rdep_abs.unwrap_or(a.rdep_cells * h_fine);
    let (v_dep, n_dep, p_dep, n_tot, n_fine, n_coarse) = {
        let mesh = app.get_resource_ref::<M>().expect("mesh resource");
        let reg = app
            .get_resource_ref::<FieldRegistry>()
            .expect("field registry");
        let mut state = reg.get_mut::<CfdState>().expect("CfdState");
        let (v, n, p) = deposit(&*mesh, &mut state, &gas, r_dep, lz);
        let mut tot = 0usize;
        let mut fine = 0usize;
        let h_tol = 0.75 * h_fine;
        for c in 0..mesh.n_cells_total() {
            if mesh.is_local_cell(c) {
                tot += 1;
                if mesh.cell_volume(c).cbrt() < h_tol * 1.5 {
                    fine += 1;
                }
            }
        }
        (v, n, p, tot, fine, tot - fine)
    };

    let mut want: Vec<f64> = GATE_TIMES
        .iter()
        .copied()
        .filter(|t| *t <= a.t_end + 1e-12)
        .collect();
    want.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let mut next = 0usize;
    let mut snaps: Vec<Snapshot> = Vec::new();

    let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
    let mut violation: Option<Violation> = None;
    let e0: f64;
    let e0_comp: f64;
    let m0: f64;
    let m0_comp: f64;

    // Step-0 scan: the initial conserved totals the conservation gate measures
    // against, plus the first positivity check.
    {
        let mesh = app.get_resource_ref::<M>().expect("mesh");
        let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
        let state = reg.get::<CfdState>().expect("CfdState");
        let (mr, mp, bad, snap) = scan(&*mesh, &state, &gas, lz, h_fine, true);
        min_rho = min_rho.min(mr);
        min_p = min_p.min(mp);
        let s = snap.expect("snapshot");
        e0 = s.energy_2d;
        e0_comp = s.energy_2d_comp;
        m0 = s.mass_2d;
        m0_comp = s.mass_2d_comp;
        if let Some((_c, x, y, rho, p)) = bad {
            violation = Some(Violation {
                step: 0,
                time: 0.0,
                x,
                y,
                rho,
                p,
            });
        }
    }

    let t_start = std::time::Instant::now();
    let mut timed_out = false;
    loop {
        let t = app
            .get_resource_ref::<SolverState>()
            .expect("solver state")
            .time;
        if t >= a.t_end - 1e-15 {
            break;
        }
        if t_start.elapsed().as_secs_f64() > a.max_secs {
            timed_out = true;
            break;
        }
        let dt_cfl = {
            let mesh = app.get_resource_ref::<M>().expect("mesh");
            let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
            let state = reg.get::<CfdState>().expect("CfdState");
            cfl_dt(&*mesh, &state, &gas, a.cfl)
        };
        let target = want.get(next).copied().unwrap_or(a.t_end).min(a.t_end);
        let dt = dt_cfl.min(target - t);
        assert!(dt.is_finite() && dt > 0.0, "non-finite dt at t={t}");
        app.add_resource(SolverConfig {
            cfl: a.cfl,
            fixed_dt: Some(dt),
            viscous: false,
        });
        for _ in 0..n_sub {
            app.run();
        }

        let (step, time) = {
            let ss = app.get_resource_ref::<SolverState>().expect("solver state");
            (ss.step, ss.time)
        };
        let at_gate = next < want.len() && time >= want[next] - 1e-15;
        {
            let mesh = app.get_resource_ref::<M>().expect("mesh");
            let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
            let state = reg.get::<CfdState>().expect("CfdState");
            let (mr, mp, bad, snap) = scan(&*mesh, &state, &gas, lz, h_fine, at_gate);
            min_rho = min_rho.min(mr);
            min_p = min_p.min(mp);
            if violation.is_none() {
                if let Some((_c, x, y, rho, p)) = bad {
                    violation = Some(Violation {
                        step,
                        time,
                        x,
                        y,
                        rho,
                        p,
                    });
                }
            }
            if let Some(mut s) = snap {
                s.time = time;
                s.steps = step;
                snaps.push(s);
            }
        }
        if at_gate {
            next += 1;
        }
        if violation.is_some() {
            break; // keep the first bad state; do not evolve past it
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();
    let (steps, t_final) = {
        let ss = app.get_resource_ref::<SolverState>().expect("solver state");
        (ss.step, ss.time)
    };
    CaseOut {
        snaps,
        e0_2d: e0,
        e0_2d_comp: e0_comp,
        m0_2d: m0,
        m0_2d_comp: m0_comp,
        min_rho,
        min_p,
        violation,
        steps,
        t_final,
        wall_s,
        n_cells_total: n_tot,
        n_cells_fine: n_fine,
        n_cells_coarse: n_coarse,
        v_dep,
        n_dep,
        p_dep,
        timed_out,
    }
}

fn eos_resources(app: &mut App, gas: IdealGas) {
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
}

/// Integrator stages per completed time step. One state update per stage, so
/// this is the per-step multiplier in the G5 round-off band (README section 3).
fn n_stages(flux: FluxKind) -> u32 {
    match flux {
        FluxKind::Hllc1 => 1,
        FluxKind::MusclHllcRk3 => 3,
    }
}

fn walls() -> BoundaryRegistry {
    BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall)
}

fn main() {
    let a = parse_args();
    let gas = IdealGas {
        gamma: GAMMA,
        r_gas: R_GAS,
    };
    let exact = read_exact(&a.reference);

    // Finest in-plane cell width, and the slab thickness. Cells are cubic at the
    // finest level, so one cell of z thickness carries EBLAST_2D * lz of energy.
    let h_fine = 2.0 * HALF / a.n as f64;
    let out = match a.mesh {
        MeshKind::Uniform | MeshKind::UniformGeneric => {
            let lz = h_fine;
            let mesh_cfg = UniformMeshConfig {
                nx: a.n,
                ny: a.n,
                nz: 1,
                ng: 2,
                bounds_lo: [-HALF, -HALF, 0.0],
                bounds_hi: [HALF, HALF, lz],
                x_edges: None,
                y_edges: None,
                z_edges: None,
            };
            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
                .add_plugins(IdealGasPlugin)
                .add_plugins(BoundaryPlugin::<UniformMesh>::new(walls()));
            let n_sub = match a.flux {
                FluxKind::Hllc1 => {
                    app.add_plugins(IntegratorPlugin::euler());
                    1
                }
                FluxKind::MusclHllcRk3 => {
                    app.add_plugins(IntegratorPlugin::rk3());
                    3
                }
            };
            let cfg = SolverConfig {
                cfl: a.cfl,
                fixed_dt: None,
                viscous: false,
            };
            match (a.mesh, a.flux) {
                (MeshKind::Uniform, FluxKind::Hllc1) => {
                    app.add_plugins(CfdStatePlugin::new(|_x| ConsVar::ZERO))
                        .add_plugins(FastFluxPlugin::new(Hllc))
                        .add_plugins(SolverPlugin::<UniformMesh>::new(cfg));
                }
                (MeshKind::Uniform, FluxKind::MusclHllcRk3) => {
                    app.add_plugins(CfdStatePlugin::new(|_x| ConsVar::ZERO))
                        .add_plugins(
                            MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod),
                        )
                        .add_plugins(SolverPlugin::<UniformMesh>::new(cfg));
                }
                (MeshKind::UniformGeneric, _) => {
                    app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
                        .add_plugins(CfdCorePlugin::<UniformMesh>::new(cfg, |_x| ConsVar::ZERO));
                }
                _ => unreachable!("argument parsing rejects the remaining combinations"),
            }
            eos_resources(&mut app, gas);
            drive::<UniformMesh>(app, &a, gas, lz, h_fine, n_sub)
        }
        MeshKind::Amr => {
            // Base grid at half the finest resolution; one level of static
            // refinement inside `amr_radius`, which contains the shock for the
            // whole run (r2(t_end) = 0.75 < 0.85). field_amr splits 2x2x2, so a
            // refined base cell becomes two z layers of four in-plane cells.
            assert!(
                a.n.is_multiple_of(2),
                "--n must be even for --mesh amr (base = n/2)"
            );
            let nc = a.n / 2;
            let dc = 2.0 * HALF / nc as f64;
            let lz = dc;
            let mut refine = Vec::new();
            for i in 0..nc {
                for j in 0..nc {
                    let x = -HALF + (i as f64 + 0.5) * dc;
                    let y = -HALF + (j as f64 + 0.5) * dc;
                    if x * x + y * y < a.amr_radius * a.amr_radius {
                        refine.push([i, j, 0]);
                    }
                }
            }
            let fcfg = ForestConfig {
                ncx: nc,
                ncy: nc,
                ncz: 1,
                bounds_lo: [-HALF, -HALF, 0.0],
                bounds_hi: [HALF, HALF, lz],
                refine,
            };
            let cfg = SolverConfig {
                cfl: a.cfl,
                fixed_dt: None,
                viscous: false,
            };
            let mut app = App::new();
            app.add_plugins(CommPlugin)
                .add_plugins(FieldRegistryPlugin)
                .add_plugins(ForestMeshPlugin(fcfg))
                .add_plugins(IdealGasPlugin)
                .add_plugins(IntegratorPlugin::euler())
                .add_plugins(BoundaryPlugin::<ForestMesh>::new(walls()))
                .add_plugins(FluxPlugin::<ForestMesh>::hllc())
                .add_plugins(CfdCorePlugin::<ForestMesh>::new(cfg, |_x| ConsVar::ZERO));
            eos_resources(&mut app, gas);
            drive::<ForestMesh>(app, &a, gas, lz, h_fine, 1)
        }
    };

    write_json(&a, &exact, &out, h_fine);
}

// ── metrics + JSON ─────────────────────────────────────────────────────────
struct L1 {
    rho: f64,
    p: f64,
    rho_full: f64,
    p_full: f64,
}

/// Area-weighted L1 over the radial bins, in the form of Kamm & Timmes eq. 79
/// (sum |exact - num| * weight / sum weight) with the annulus area as weight.
fn l1_of(snap: &Snapshot, exact: &ExactBins, ti: usize) -> L1 {
    let dr = R_BIN_MAX / N_BINS as f64;
    let mut acc = [0.0f64; 8]; // rho, p, w (window); rho, p, w (full); pad
    for b in 0..N_BINS {
        if !snap.bin_rho[b].is_finite() {
            continue;
        }
        let r_lo = b as f64 * dr;
        let r_hi = r_lo + dr;
        let w = r_hi * r_hi - r_lo * r_lo; // proportional to the annulus area
        let drho = (snap.bin_rho[b] - exact.rho[ti][b]).abs();
        let dp = (snap.bin_p[b] - exact.p[ti][b]).abs();
        acc[3] += drho * w;
        acc[4] += dp * w;
        acc[5] += w;
        let rc = exact.r[b];
        if (L1_LO..=L1_HI).contains(&rc) {
            acc[0] += drho * w;
            acc[1] += dp * w;
            acc[2] += w;
        }
    }
    L1 {
        rho: if acc[2] > 0.0 {
            acc[0] / acc[2]
        } else {
            f64::NAN
        },
        p: if acc[2] > 0.0 {
            acc[1] / acc[2]
        } else {
            f64::NAN
        },
        rho_full: if acc[5] > 0.0 {
            acc[3] / acc[5]
        } else {
            f64::NAN
        },
        p_full: if acc[5] > 0.0 {
            acc[4] / acc[5]
        } else {
            f64::NAN
        },
    }
}

struct RayStats {
    mean: f64,
    min: f64,
    max: f64,
    asym: f64,
    n: usize,
}

fn ray_stats(rays: &[f64]) -> RayStats {
    let good: Vec<f64> = rays.iter().copied().filter(|r| r.is_finite()).collect();
    if good.is_empty() {
        return RayStats {
            mean: f64::NAN,
            min: f64::NAN,
            max: f64::NAN,
            asym: f64::NAN,
            n: 0,
        };
    }
    let mean = good.iter().sum::<f64>() / good.len() as f64;
    let min = good.iter().copied().fold(f64::INFINITY, f64::min);
    let max = good.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // Only meaningful when every sector found a crossing; otherwise the spread
    // is over a subset and the JSON's `rays_found` says so.
    RayStats {
        mean,
        min,
        max,
        asym: (max - min) / mean,
        n: good.len(),
    }
}

fn jnum(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.12e}")
    } else {
        "null".to_string()
    }
}

/// Full round-trip precision, for the conserved totals only. 13 significant
/// digits (what [`jnum`] prints) resolve a *relative* energy drift only to
/// ~1e-13, which is coarser than the drift itself at `n = 100` (4e-14) and
/// coarser than the G5 band there (3e-13), so `sweep.py` could not
/// independently verify either. 17 digits round-trip exactly, so the Python
/// recomputation of the drift is bit-for-bit the same arithmetic.
fn jnum17(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.17e}")
    } else {
        "null".to_string()
    }
}

fn jarr(v: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&jnum(*x));
    }
    s.push(']');
    s
}

fn write_json(a: &Args, exact: &ExactBins, out: &CaseOut, h_fine: f64) {
    let mut j = String::new();
    let host = std::env::var("MAC_RUN_HOST")
        .unwrap_or_else(|_| std::env::var("HOSTNAME").unwrap_or_else(|_| "unknown".into()));
    let _ = writeln!(j, "{{");
    let _ = writeln!(j, "  \"label\": \"{}\",", a.label);
    let _ = writeln!(
        j,
        "  \"mesh\": \"{}\", \"flux\": \"{}\",",
        match a.mesh {
            MeshKind::Uniform => "uniform",
            MeshKind::UniformGeneric => "uniform-generic",
            MeshKind::Amr => "amr",
        },
        match a.flux {
            FluxKind::Hllc1 => "hllc1",
            FluxKind::MusclHllcRk3 => "muscl_hllc_rk3",
        }
    );
    let _ = writeln!(j, "  \"n_fine\": {}, \"h_fine\": {},", a.n, jnum(h_fine));
    let _ = writeln!(
        j,
        "  \"n_cells_total\": {}, \"n_cells_fine\": {}, \"n_cells_coarse\": {},",
        out.n_cells_total, out.n_cells_fine, out.n_cells_coarse
    );
    let _ = writeln!(
        j,
        "  \"rdep\": {}, \"rdep_cells\": {}, \"v_dep\": {}, \"n_dep_cells\": {}, \"p_dep\": {},",
        jnum(a.rdep_abs.unwrap_or(a.rdep_cells * h_fine)),
        jnum(a.rdep_abs.map(|r| r / h_fine).unwrap_or(a.rdep_cells)),
        jnum(out.v_dep),
        out.n_dep,
        jnum(out.p_dep)
    );
    let _ = writeln!(
        j,
        "  \"gamma\": {}, \"rho0\": {}, \"eblast_2d\": {}, \"p_ambient\": {}, \"cfl\": {},",
        jnum(GAMMA),
        jnum(RHO0),
        jnum(EBLAST_2D),
        jnum(P_AMBIENT),
        jnum(a.cfl)
    );
    let _ = writeln!(
        j,
        "  \"steps\": {}, \"t_final\": {}, \"wall_seconds\": {}, \"timed_out\": {},",
        out.steps,
        jnum(out.t_final),
        jnum(out.wall_s),
        out.timed_out
    );
    let _ = writeln!(
        j,
        "  \"host\": \"{host}\", \"arch\": \"{}\",",
        std::env::consts::ARCH
    );
    let _ = writeln!(
        j,
        "  \"min_rho\": {}, \"min_p\": {},",
        jnum(out.min_rho),
        jnum(out.min_p)
    );
    match &out.violation {
        None => {
            let _ = writeln!(j, "  \"positivity_violation\": null,");
        }
        Some(v) => {
            let _ = writeln!(
                j,
                "  \"positivity_violation\": {{\"step\": {}, \"time\": {}, \"x\": {}, \"y\": {}, \"rho\": {}, \"p\": {}}},",
                v.step, jnum(v.time), jnum(v.x), jnum(v.y), jnum(v.rho), jnum(v.p)
            );
        }
    }
    let _ = writeln!(j, "  \"energy_2d_initial\": {},", jnum17(out.e0_2d));
    let _ = writeln!(
        j,
        "  \"energy_2d_initial_comp\": {},",
        jnum17(out.e0_2d_comp)
    );
    let _ = writeln!(j, "  \"rk_stages\": {},", n_stages(a.flux));
    let _ = writeln!(j, "  \"mass_2d_initial\": {},", jnum17(out.m0_2d));
    let _ = writeln!(j, "  \"mass_2d_initial_comp\": {},", jnum17(out.m0_2d_comp));
    let _ = writeln!(j, "  \"r_bin_centers\": {},", jarr(&exact.r));
    let _ = writeln!(j, "  \"snapshots\": [");
    for (si, s) in out.snaps.iter().enumerate() {
        let ti = GATE_TIMES.iter().position(|g| (g - s.time).abs() < 1e-9);
        let _ = writeln!(j, "    {{");
        let _ = writeln!(j, "      \"time\": {},", jnum(s.time));
        let _ = writeln!(j, "      \"steps\": {},", s.steps);
        let r2x = ti.map(|i| exact.r2[i]).unwrap_or(f64::NAN);
        let _ = writeln!(j, "      \"r2_exact\": {},", jnum(r2x));
        let _ = writeln!(j, "      \"contours\": [");
        for (ci, thr) in RHO_CONTOURS.iter().enumerate() {
            let st = ray_stats(&s.ray_r[ci]);
            let rx = ti.map(|i| exact.r_contour[i][ci]).unwrap_or(f64::NAN);
            let _ = writeln!(
                j,
                "        {{\"rho\": {}, \"r_exact\": {}, \"r_mean\": {}, \"r_min\": {}, \"r_max\": {}, \"rays_found\": {}, \"asymmetry\": {}, \"rel_error\": {}, \"rays\": {}}}{}",
                jnum(*thr),
                jnum(rx),
                jnum(st.mean),
                jnum(st.min),
                jnum(st.max),
                st.n,
                jnum(st.asym),
                jnum(if rx.is_finite() && st.mean.is_finite() { (st.mean - rx) / rx } else { f64::NAN }),
                jarr(&s.ray_r[ci]),
                if ci + 1 == N_CONTOURS { "" } else { "," }
            );
        }
        let _ = writeln!(j, "      ],");
        {
            let st = ray_stats(&s.front_r);
            let rx = ti.map(|i| exact.r_front_mw[i]).unwrap_or(f64::NAN);
            let _ = writeln!(
                j,
                "      \"front_mw\": {{\"excess_floor\": {}, \"r_exact\": {}, \"r_mean\": {}, \"r_min\": {}, \"r_max\": {}, \"rays_found\": {}, \"asymmetry\": {}, \"abs_error\": {}, \"rel_error\": {}, \"rays\": {}}},",
                jnum(RHO_EXCESS_FLOOR),
                jnum(rx),
                jnum(st.mean),
                jnum(st.min),
                jnum(st.max),
                st.n,
                jnum(st.asym),
                jnum(if rx.is_finite() && st.mean.is_finite() { st.mean - rx } else { f64::NAN }),
                jnum(if rx.is_finite() && st.mean.is_finite() { (st.mean - rx) / rx } else { f64::NAN }),
                jarr(&s.front_r)
            );
        }
        let _ = writeln!(
            j,
            "      \"energy_2d\": {}, \"energy_drift\": {},",
            jnum17(s.energy_2d),
            jnum17((s.energy_2d - out.e0_2d) / out.e0_2d)
        );
        let _ = writeln!(
            j,
            "      \"energy_2d_comp\": {}, \"energy_drift_comp\": {},",
            jnum17(s.energy_2d_comp),
            jnum17((s.energy_2d_comp - out.e0_2d_comp) / out.e0_2d_comp)
        );
        let _ = writeln!(
            j,
            "      \"mass_2d\": {}, \"mass_drift\": {},",
            jnum17(s.mass_2d),
            jnum17((s.mass_2d - out.m0_2d) / out.m0_2d)
        );
        let _ = writeln!(
            j,
            "      \"mass_2d_comp\": {}, \"mass_drift_comp\": {},",
            jnum17(s.mass_2d_comp),
            jnum17((s.mass_2d_comp - out.m0_2d_comp) / out.m0_2d_comp)
        );
        if let Some(i) = ti {
            let l1 = l1_of(s, exact, i);
            let _ = writeln!(
                j,
                "      \"l1_rho\": {}, \"l1_p\": {}, \"l1_rho_full\": {}, \"l1_p_full\": {},",
                jnum(l1.rho),
                jnum(l1.p),
                jnum(l1.rho_full),
                jnum(l1.p_full)
            );
        }
        let _ = writeln!(j, "      \"bin_rho\": {},", jarr(&s.bin_rho));
        let _ = writeln!(j, "      \"bin_p\": {},", jarr(&s.bin_p));
        let _ = writeln!(j, "      \"bin_ur\": {}", jarr(&s.bin_ur));
        let _ = writeln!(
            j,
            "    }}{}",
            if si + 1 == out.snaps.len() { "" } else { "," }
        );
    }
    let _ = writeln!(j, "  ]");
    let _ = writeln!(j, "}}");

    if let Some(dir) = a.out.parent() {
        std::fs::create_dir_all(dir).expect("cannot create output directory");
    }
    std::fs::write(&a.out, &j).expect("cannot write case JSON");

    // Console summary (the authoritative verdict is sweep.py, from this JSON).
    println!("case {} -> {}", a.label, a.out.display());
    println!(
        "  cells {} (fine {} / coarse {}), steps {}, t_final {:.6}, wall {:.1}s on {} ({})",
        out.n_cells_total,
        out.n_cells_fine,
        out.n_cells_coarse,
        out.steps,
        out.t_final,
        out.wall_s,
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into()),
        std::env::consts::ARCH
    );
    println!(
        "  min_rho {:.6e}  min_p {:.6e}  violation {}",
        out.min_rho,
        out.min_p,
        out.violation.is_some()
    );
    for s in &out.snaps {
        if let Some(i) = GATE_TIMES.iter().position(|g| (g - s.time).abs() < 1e-9) {
            let l1 = l1_of(s, exact, i);
            let st = ray_stats(&s.ray_r[0]);
            let rx = exact.r_contour[i][0];
            let fs = ray_stats(&s.front_r);
            let fx = exact.r_front_mw[i];
            println!(
                "  t={:.2}  GATED R_front {:.6} vs {:.6} ({:+.4} = {:+.2} h, {:+.3}%, {}/{} rays, asym {:.3}%)",
                s.time,
                fs.mean,
                fx,
                fs.mean - fx,
                (fs.mean - fx) / h_fine,
                100.0 * (fs.mean - fx) / fx,
                fs.n,
                N_SECTORS,
                100.0 * fs.asym
            );
            println!(
                "          reported R(rho=2) {:.6} vs {:.6} ({:+.3}%, {}/{} rays)  asym {:.3}%  L1rho {:.4e}  L1p {:.4e}  dE {:+.3e}",
                st.mean,
                rx,
                100.0 * (st.mean - rx) / rx,
                st.n,
                N_SECTORS,
                100.0 * st.asym,
                l1.rho,
                l1.p,
                (s.energy_2d - out.e0_2d) / out.e0_2d
            );
        }
    }
    if out.timed_out {
        println!(
            "  WALL-CLOCK CAP HIT at --max-secs {}: this case is INCOMPLETE",
            a.max_secs
        );
        std::process::exit(2);
    }
}
