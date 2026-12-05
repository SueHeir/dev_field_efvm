//! `bench_mms_viscous_operator` — cross-validate `cfd_solver`'s viscous operator
//! against the **continuum** viscous terms of a manufactured solution.
//!
//! See `bands.toml` (committed before this file existed) and `README.md`.
//!
//! # What is under test, exactly
//!
//! For every cell, interior and ghost, the conserved state is set from the
//! analytic field. Then, with no time integration, no source term, no boundary
//! condition and no Riemann solver:
//!
//! ```text
//!   D_i = Σ_axis [ τ_{i,axis}|₊ − τ_{i,axis}|₋ ] / Δx_axis          →  (∇·τ)_i
//!   W   = Σ_axis [ (τ·ū)_axis|₊ − (τ·ū)_axis|₋ ] / Δx_axis          →  ∇·(τ·u)
//!   C   = Σ_axis [ −q_axis|₊    + q_axis|₋    ] / Δx_axis           →  ∇·(κ∇T)
//!   E   = Σ_axis [ G_axis|₊     − G_axis|₋    ] / Δx_axis           →  W + C
//! ```
//!
//! where every face value comes from `cfd_solver::viscous_face_flux` — the
//! production function — and `(τ·ū)` is recovered from its output exactly as
//! `flux.energy + flux.heat`, with no re-derivation. The right-hand sides come
//! from `field.rs`, which differentiates the Newtonian stress tensor in closed
//! form and nowhere consults `cfd_solver`.
//!
//! Two variants of the per-cell input:
//!
//! * `stencil` — `ViscousCellState` from `cfd_solver::viscous_cell_states`, i.e.
//!   the production path including its centred-difference cell gradients.
//! * `analytic-grad` — `ViscousCellState` assembled here from the analytic
//!   solution, with the **exact** cell-centred `∂u_i/∂x_j` in `grad`. This
//!   isolates the stress-tensor assembly inside `viscous_face_flux` from the
//!   gradient stencil that feeds it.
//!
//! The `stencil` variant additionally asserts that its reconstructed divergence
//! is **bitwise** the `rhs` that `cfd_solver::assemble_viscous` writes, so there
//! is no doubt that the thing measured is the shipped operator.

mod field;

use cfd_eos::{IdealGas, Viscosity};
use cfd_solver::{
    assemble_viscous, axis_centre_coords, viscous_cell_states, viscous_face_flux, ViscousCellState,
};
use cfd_state::{CfdState, ConsVar};
use field::{Local, Manufactured, Transport};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use std::fmt::Write as _;
use std::path::PathBuf;

// ─── The declaration. These constants ARE the band; bands.toml is its prose. ──

const LADDER: [usize; 5] = [8, 16, 32, 64, 128];
const FITTED_ORDER_MIN: f64 = 1.70;
const FITTED_ORDER_MAX: f64 = 2.30;
const FINEST_PAIR_ORDER_MIN: f64 = 1.75;
const FINEST_PAIR_ORDER_MAX: f64 = 2.25;
/// A ladder point below this multiple of the round-off floor is excluded from
/// the fit and reported as ROUNDOFF-LIMITED.
const ROUNDOFF_MARGIN: f64 = 100.0;
/// Fewer usable ladder points than this and the case reports WITHHELD.
const MIN_FIT_POINTS: usize = 3;
/// Off-diagonal second derivatives must be at least this fraction of the
/// diagonal ones, or the "mixed derivatives are live" claim is vacuous.
const MIXED_DERIV_MIN_FRACTION: f64 = 0.1;
/// A "stretched" mesh must really be stretched.
const MIN_STRETCH_RATIO: f64 = 2.0;
/// The analytic-vs-finite-difference check on `field.rs`'s own algebra.
const SELF_CHECK_TOL: f64 = 1.0e-7;

const GAS: IdealGas = IdealGas { gamma: 1.4, r_gas: 287.058 };
const MU_PINNED: f64 = 0.25;

const QUANTITIES: [&str; 4] = ["mom", "work", "cond", "energy"];

// ─── Cases ───────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Debug)]
enum Stretch {
    Uniform,
    /// y: symmetric tanh map; z: one-sided exponential map. x is always uniform
    /// because `UniformMesh` stretches y and z only.
    TanhExp,
}

struct Case {
    id: &'static str,
    field: &'static str,
    stretch: Stretch,
    visc: Viscosity,
}

fn cases() -> Vec<Case> {
    vec![
        Case {
            id: "trig3d-uniform",
            field: "trig3d",
            stretch: Stretch::Uniform,
            visc: Viscosity::Constant(MU_PINNED),
        },
        Case {
            id: "taylor-green-uniform",
            field: "taylor_green",
            stretch: Stretch::Uniform,
            visc: Viscosity::Constant(MU_PINNED),
        },
        Case {
            id: "trig3d-stretched",
            field: "trig3d",
            stretch: Stretch::TanhExp,
            visc: Viscosity::Constant(MU_PINNED),
        },
        Case {
            id: "trig3d-stretched-sutherland",
            field: "trig3d",
            stretch: Stretch::TanhExp,
            visc: Viscosity::Sutherland,
        },
    ]
}

/// `y = ½[1 + tanh(a(2ξ−1))/tanh(a)]`, a fixed symmetric map: cells cluster at
/// both ends. The map does **not** depend on `n`, so refining the ladder refines
/// one fixed geometry instead of drifting towards a different mesh family.
fn tanh_edges(n: usize) -> Vec<f64> {
    const A: f64 = 1.5;
    (0..=n)
        .map(|i| {
            let xi = i as f64 / n as f64;
            0.5 * (1.0 + (A * (2.0 * xi - 1.0)).tanh() / A.tanh())
        })
        .collect()
}

/// `z = (e^{bξ} − 1)/(e^b − 1)`, a fixed one-sided map: cells cluster at `z = 0`
/// only. Deliberately a *different shape* from the y map, so that confusing the
/// two axes is visible.
fn exp_edges(n: usize) -> Vec<f64> {
    const B: f64 = 1.6;
    let den = B.exp() - 1.0;
    (0..=n).map(|i| ((B * (i as f64 / n as f64)).exp() - 1.0) / den).collect()
}

fn build_mesh(stretch: Stretch, n: usize) -> UniformMesh {
    let (y_edges, z_edges) = match stretch {
        Stretch::Uniform => (None, None),
        Stretch::TanhExp => (Some(tanh_edges(n)), Some(exp_edges(n))),
    };
    UniformMesh::from_config(&UniformMeshConfig {
        nx: n,
        ny: n,
        nz: n,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [field::L, field::L, field::L],
        y_edges,
        z_edges,
    })
}

// ─── Norms ───────────────────────────────────────────────────────────────────

/// Volume-weighted discrete L2 (an RMS, so it is mesh-size independent) and L∞,
/// for the error and for the reference field itself.
#[derive(Clone, Copy, Default, Debug)]
struct Norm {
    w: f64,
    we2: f64,
    linf: f64,
    ref_we2: f64,
    ref_linf: f64,
}

impl Norm {
    fn add(&mut self, vol: f64, err2: f64, ref2: f64) {
        self.w += vol;
        self.we2 += vol * err2;
        self.ref_we2 += vol * ref2;
        self.linf = self.linf.max(err2.sqrt());
        self.ref_linf = self.ref_linf.max(ref2.sqrt());
    }
    fn l2(&self) -> f64 {
        (self.we2 / self.w).sqrt()
    }
    fn ref_l2(&self) -> f64 {
        (self.ref_we2 / self.w).sqrt()
    }
    fn rel(&self) -> f64 {
        let r = self.ref_l2();
        if r > 0.0 {
            self.l2() / r
        } else {
            f64::NAN
        }
    }
}

/// One (case, variant, level) measurement.
#[derive(Clone, Debug)]
struct Level {
    n: usize,
    h: f64,
    /// Smallest cell thickness anywhere on the mesh — the round-off floor uses
    /// this, not the nominal `h`.
    h_min: f64,
    stretch_ratio: [f64; 3],
    /// `[mom, work, cond, energy]` over the inner region, and over the full
    /// interior (diagnostic).
    inner: [Norm; 4],
    full: [Norm; 4],
    floor: [f64; 4],
    /// Max |∇·u| over the inner region.
    div_u_l2: f64,
    /// Bitwise agreement with `assemble_viscous` (only meaningful for `stencil`).
    bitwise_ok: bool,
    bitwise_cells: usize,
}

// ─── The measurement ─────────────────────────────────────────────────────────

fn analytic_state(f: &Manufactured, tr: &Transport, x: [f64; 3]) -> ViscousCellState {
    let t = f.t.value(x);
    let (mu, _) = tr.mu(t);
    let (kappa, _) = tr.kappa(t);
    ViscousCellState {
        vel: [f.vel[0].value(x), f.vel[1].value(x), f.vel[2].value(x)],
        t,
        mu,
        kappa,
        grad: f.grad_vel(x),
        has_grad: true,
    }
}

fn measure(case: &Case, variant: &str, n: usize) -> Level {
    let f = Manufactured::by_name(case.field).expect("unknown field");
    let tr = Transport { visc: case.visc, gas: GAS };
    let mesh = build_mesh(case.stretch, n);
    let ncells = mesh.n_cells_total();
    let ng = mesh.n_ghost();
    let [ni, nj, nk] = mesh.dims();

    // Conserved state from the analytic field, EVERY cell including corner
    // ghosts, so nothing in the measurement comes from a boundary condition.
    let mut u = vec![ConsVar::ZERO; ncells];
    for (c, slot) in u.iter_mut().enumerate() {
        let x = mesh.cell_centroid(c);
        *slot = f.cons([x[0], x[1], x[2]], &GAS);
    }

    let cells: Vec<ViscousCellState> = match variant {
        "stencil" => viscous_cell_states(&mesh, &u, None, &GAS, &case.visc),
        "analytic-grad" => (0..ncells)
            .map(|c| {
                let x = mesh.cell_centroid(c);
                analytic_state(&f, &tr, [x[0], x[1], x[2]])
            })
            .collect(),
        other => panic!("unknown variant {other}"),
    };

    // The reference `rhs`, for the bitwise identity check.
    let reference_rhs: Option<Vec<ConsVar>> = if variant == "stencil" {
        let mut st = CfdState { u: u.clone(), rhs: vec![ConsVar::ZERO; ncells], u0: Vec::new() };
        assemble_viscous(&mesh, &mut st, None, &GAS, &case.visc);
        Some(st.rhs)
    } else {
        None
    };
    drop(u);

    let coord = axis_centre_coords(&mesh);
    let mut lvl = Level {
        n,
        h: field::L / n as f64,
        h_min: f64::INFINITY,
        stretch_ratio: [1.0; 3],
        inner: [Norm::default(); 4],
        full: [Norm::default(); 4],
        floor: [0.0; 4],
        div_u_l2: 0.0,
        bitwise_ok: true,
        bitwise_cells: 0,
    };
    for axis in 0..3 {
        let m = [ni, nj, nk][axis];
        let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
        for i in 0..m {
            let s = mesh.spacing(axis, i);
            lo = lo.min(s);
            hi = hi.max(s);
        }
        lvl.stretch_ratio[axis] = hi / lo;
        lvl.h_min = lvl.h_min.min(lo);
    }

    // Scales for the round-off floor (declared formula, bands.toml [roundoff]).
    let (mut mu_max, mut vel_max, mut kappa_max, mut t_max) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for c in 0..ncells {
        let s = &cells[c];
        mu_max = mu_max.max(s.mu.abs());
        kappa_max = kappa_max.max(s.kappa.abs());
        t_max = t_max.max(s.t.abs());
        for i in 0..3 {
            vel_max = vel_max.max(s.vel[i].abs());
        }
    }
    let eps = f64::EPSILON;
    let inv_h2 = 1.0 / (lvl.h_min * lvl.h_min);
    let q_mom = mu_max * vel_max;
    let q_work = mu_max * vel_max * vel_max;
    let q_cond = kappa_max * t_max;
    lvl.floor = [
        16.0 * eps * q_mom * inv_h2,
        16.0 * eps * q_work * inv_h2,
        16.0 * eps * q_cond * inv_h2,
        16.0 * eps * q_work.max(q_cond) * inv_h2,
    ];

    let mut div_u_w = 0.0;
    let mut div_u_we2 = 0.0;

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let interior = [i, j, k];
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);

                // The discrete flux divergence, axis by axis, in the SAME order
                // and with the same arithmetic as `assemble_viscous`.
                let sc = cells[c];
                let mut d_mom = [0.0f64; 3];
                let mut d_work = 0.0;
                let mut d_cond = 0.0;
                let mut d_energy = 0.0;
                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    let r = raw[axis];
                    let h_lo = coord[axis][r] - coord[axis][r - 1];
                    let h_hi = coord[axis][r + 1] - coord[axis][r];
                    let f_lo = viscous_face_flux(axis, &cells[c_lo], &sc, h_lo);
                    let f_hi = viscous_face_flux(axis, &sc, &cells[c_hi], h_hi);
                    let inv_w = 1.0 / mesh.spacing(axis, interior[axis]);
                    for m in 0..3 {
                        d_mom[m] += (f_hi.stress[m] - f_lo.stress[m]) * inv_w;
                    }
                    // `energy = Σ τ_i ū_i − heat`, so the stress-work half is
                    // recovered exactly as `energy + heat` and the conduction
                    // half as `−heat`. No re-derivation of either.
                    d_work += ((f_hi.energy + f_hi.heat) - (f_lo.energy + f_lo.heat)) * inv_w;
                    d_cond += (-f_hi.heat + f_lo.heat) * inv_w;
                    d_energy += (f_hi.energy - f_lo.energy) * inv_w;
                }

                if let Some(rhs) = &reference_rhs {
                    // Bitwise: the operator IS the difference of these face
                    // fluxes, so what is measured here is what ships.
                    let r = rhs[c];
                    let same = r.rho_u == d_mom[0]
                        && r.rho_v == d_mom[1]
                        && r.rho_w == d_mom[2]
                        && r.rho_e == d_energy;
                    lvl.bitwise_ok &= same;
                    lvl.bitwise_cells += 1;
                }

                let xc = mesh.cell_centroid(c);
                let a: Local = field::local(&f, &tr, [xc[0], xc[1], xc[2]]);
                let vol = mesh.cell_volume(c);

                let e_mom: f64 = (0..3).map(|m| (d_mom[m] - a.div_tau[m]).powi(2)).sum();
                let r_mom: f64 = (0..3).map(|m| a.div_tau[m].powi(2)).sum();
                let errs = [
                    (e_mom, r_mom),
                    ((d_work - a.work).powi(2), a.work * a.work),
                    ((d_cond - a.cond).powi(2), a.cond * a.cond),
                    ((d_energy - a.energy()).powi(2), a.energy() * a.energy()),
                ];
                for (q, (e2, r2)) in errs.iter().enumerate() {
                    lvl.full[q].add(vol, *e2, *r2);
                }
                let inner = i > 0 && i + 1 < ni && j > 0 && j + 1 < nj && k > 0 && k + 1 < nk;
                if inner {
                    for (q, (e2, r2)) in errs.iter().enumerate() {
                        lvl.inner[q].add(vol, *e2, *r2);
                    }
                    div_u_w += vol;
                    div_u_we2 += vol * a.div_u * a.div_u;
                }
            }
        }
    }
    lvl.div_u_l2 = (div_u_we2 / div_u_w).sqrt();
    lvl
}

/// Max off-diagonal vs max diagonal `|∂²u_i/∂x_j∂x_m|` over the inner region —
/// the "mixed derivatives are live" non-vacuity check. A property of the field,
/// so it is evaluated once, on the coarsest mesh.
fn mixed_derivative_strength(case: &Case, n: usize) -> (f64, f64) {
    let f = Manufactured::by_name(case.field).unwrap();
    let mesh = build_mesh(case.stretch, n);
    let [ni, nj, nk] = mesh.dims();
    let (mut off, mut diag) = (0.0f64, 0.0f64);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let x = mesh.cell_centroid(mesh.idx(i, j, k));
                let x = [x[0], x[1], x[2]];
                for c in 0..3 {
                    for a in 0..3 {
                        for b in 0..3 {
                            let v = f.vel[c].dd(x, a, b).abs();
                            if a == b {
                                diag = diag.max(v);
                            } else {
                                off = off.max(v);
                            }
                        }
                    }
                }
            }
        }
    }
    (off, diag)
}

// ─── Order fits and verdicts ─────────────────────────────────────────────────

/// Least-squares slope of `log(err)` against `log(h)`: the observed order of
/// accuracy. `err ~ C h^p` ⇒ `log err = log C + p log h`, so the slope IS `p`.
fn fitted_order(h: &[f64], e: &[f64]) -> f64 {
    let n = h.len() as f64;
    let (lx, ly): (Vec<f64>, Vec<f64>) =
        (h.iter().map(|v| v.ln()).collect(), e.iter().map(|v| v.ln()).collect());
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum();
    let den: f64 = lx.iter().map(|a| (a - mx) * (a - mx)).sum();
    num / den
}

fn pair_order(h0: f64, e0: f64, h1: f64, e1: f64) -> f64 {
    (e0 / e1).ln() / (h0 / h1).ln()
}

#[derive(Clone, Debug)]
struct Verdict {
    label: String,
    pass: bool,
    withheld: bool,
    detail: String,
}

fn main() {
    let mut argv: Vec<String> = std::env::args().skip(1).collect();
    let mut out = PathBuf::from("examples/bench_mms_viscous_operator/results");
    let mut max_n = usize::MAX;
    let mut allow_fail = false;
    let mut only: Vec<String> = Vec::new();
    let mut tag = String::from("main");
    let mut i = 0;
    while i < argv.len() {
        match argv[i].as_str() {
            "--out" => {
                out = PathBuf::from(argv[i + 1].clone());
                i += 2;
            }
            "--max-n" => {
                max_n = argv[i + 1].parse().expect("--max-n");
                i += 2;
            }
            "--tag" => {
                tag = argv[i + 1].clone();
                i += 2;
            }
            "--allow-fail" => {
                allow_fail = true;
                i += 1;
            }
            "--help" | "-h" => {
                println!(
                    "usage: bench_mms_viscous_operator [CASE ...] [--out DIR] [--max-n N] \
                     [--tag NAME] [--allow-fail]\ncases: {}",
                    cases().iter().map(|c| c.id).collect::<Vec<_>>().join(", ")
                );
                return;
            }
            s if s.starts_with("--") => panic!("unknown flag {s}"),
            _ => {
                only.push(argv[i].clone());
                i += 1;
            }
        }
    }
    argv.clear();
    std::fs::create_dir_all(&out).expect("create --out dir");

    let ladder: Vec<usize> = LADDER.iter().copied().filter(|n| *n <= max_n).collect();
    let mut verdicts: Vec<Verdict> = Vec::new();
    let mut csv = String::from(
        "case,variant,region,quantity,n,h,h_min,l2,linf,ref_l2,rel_l2,floor,pair_order\n",
    );
    let mut summary = String::from(
        "case,variant,quantity,fitted_order,finest_pair_order,monotone,finest_l2,finest_rel,\
         points_used,verdict\n",
    );

    println!("bench_mms_viscous_operator  tag={tag}");
    println!("  ladder: {ladder:?}");
    println!(
        "  bands: fitted order [{FITTED_ORDER_MIN}, {FITTED_ORDER_MAX}], \
         finest pair [{FINEST_PAIR_ORDER_MIN}, {FINEST_PAIR_ORDER_MAX}], monotone required"
    );
    println!("  host: {}", std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into()));
    println!();

    // ── Non-vacuity: the analytic reference's own algebra ────────────────────
    let tg_identity = field::taylor_green_matches_product_form();
    verdicts.push(Verdict {
        label: "nonvacuity/taylor-green-identity".into(),
        pass: tg_identity < 1e-12,
        withheld: false,
        detail: format!("worst |series - product form| = {tg_identity:.3e} (tol 1e-12)"),
    });
    println!("taylor-green plane-wave identity: {tg_identity:.3e}");

    for case in cases().iter().filter(|c| only.is_empty() || only.iter().any(|o| o == c.id)) {
        let f = Manufactured::by_name(case.field).unwrap();
        let tr = Transport { visc: case.visc, gas: GAS };
        tr.assert_matches_cfd_eos(300.0);
        tr.assert_matches_cfd_eos(271.3);

        let sc = field::self_check(&f, &tr, 32);
        println!(
            "[{}] self-check: worst relative mismatch {:.3e} on {} over {} comparisons (tol {:.0e})",
            case.id, sc.worst, sc.what, sc.checks, SELF_CHECK_TOL
        );
        verdicts.push(Verdict {
            label: format!("{}/nonvacuity/analytic-algebra-independent", case.id),
            pass: sc.worst <= SELF_CHECK_TOL,
            withheld: false,
            detail: format!("worst {:.3e} on {} over {} comparisons", sc.worst, sc.what, sc.checks),
        });

        let (off, diag) = mixed_derivative_strength(case, ladder[0]);
        let mixed_ok = off >= MIXED_DERIV_MIN_FRACTION * diag && off > 0.0;
        println!(
            "[{}] mixed second derivatives: max|off-diag| {:.4e} vs max|diag| {:.4e} (ratio {:.3})",
            case.id,
            off,
            diag,
            off / diag
        );
        verdicts.push(Verdict {
            label: format!("{}/nonvacuity/mixed-derivatives-live", case.id),
            pass: mixed_ok,
            withheld: false,
            detail: format!("off {off:.4e} / diag {diag:.4e} = {:.3}", off / diag),
        });

        for variant in ["stencil", "analytic-grad"] {
            let mut levels: Vec<Level> = Vec::new();
            for &n in &ladder {
                let t0 = std::time::Instant::now();
                let lvl = measure(case, variant, n);
                println!(
                    "[{}/{}] n={:4}  h_min={:.4e}  stretch={:.2}/{:.2}/{:.2}  \
                     L2: mom {:.4e} work {:.4e} cond {:.4e} energy {:.4e}  ({:.1}s)",
                    case.id,
                    variant,
                    n,
                    lvl.h_min,
                    lvl.stretch_ratio[0],
                    lvl.stretch_ratio[1],
                    lvl.stretch_ratio[2],
                    lvl.inner[0].l2(),
                    lvl.inner[1].l2(),
                    lvl.inner[2].l2(),
                    lvl.inner[3].l2(),
                    t0.elapsed().as_secs_f64()
                );
                levels.push(lvl);
            }

            // Non-vacuity that depends on the levels.
            if variant == "stencil" {
                let ok = levels.iter().all(|l| l.bitwise_ok && l.bitwise_cells > 0);
                verdicts.push(Verdict {
                    label: format!("{}/nonvacuity/is-the-production-operator", case.id),
                    pass: ok,
                    withheld: false,
                    detail: format!(
                        "reconstructed divergence bitwise == assemble_viscous rhs for {} cells \
                         across {} levels",
                        levels.iter().map(|l| l.bitwise_cells).sum::<usize>(),
                        levels.len()
                    ),
                });
            }
            if case.stretch == Stretch::TanhExp {
                let worst = levels
                    .iter()
                    .map(|l| l.stretch_ratio[1].min(l.stretch_ratio[2]))
                    .fold(f64::INFINITY, f64::min);
                verdicts.push(Verdict {
                    label: format!("{}/{}/nonvacuity/stretch-real", case.id, variant),
                    pass: worst >= MIN_STRETCH_RATIO,
                    withheld: false,
                    detail: format!("worst min(y,z) spacing ratio {worst:.3} (need >= {MIN_STRETCH_RATIO})"),
                });
            }
            let div_u = levels.last().unwrap().div_u_l2;
            let expect_solenoidal = case.field == "taylor_green";
            verdicts.push(Verdict {
                label: format!("{}/{}/nonvacuity/dilatation-live", case.id, variant),
                pass: if expect_solenoidal { div_u < 1e-12 } else { div_u > 0.0 },
                withheld: false,
                detail: if expect_solenoidal {
                    format!("L2(div u) = {div_u:.3e}, declared solenoidal: this case cannot see the Stokes trace term")
                } else {
                    format!("L2(div u) = {div_u:.4e} > 0, Stokes trace term live")
                },
            });

            for (q, qname) in QUANTITIES.iter().enumerate() {
                type Pick = fn(&Level) -> [Norm; 4];
                let regions: [(&str, Pick); 2] = [
                    ("inner", |l: &Level| l.inner),
                    ("full-interior", |l: &Level| l.full),
                ];
                for (region, norms) in regions {
                    let mut hs = Vec::new();
                    let mut es = Vec::new();
                    let mut used = Vec::new();
                    for (li, l) in levels.iter().enumerate() {
                        let nm = norms(l)[q];
                        let limited = nm.l2() < ROUNDOFF_MARGIN * l.floor[q];
                        let po = if li > 0 {
                            pair_order(
                                levels[li - 1].h,
                                norms(&levels[li - 1])[q].l2(),
                                l.h,
                                nm.l2(),
                            )
                        } else {
                            f64::NAN
                        };
                        writeln!(
                            csv,
                            "{},{},{},{},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.6}",
                            case.id,
                            variant,
                            region,
                            qname,
                            l.n,
                            l.h,
                            l.h_min,
                            nm.l2(),
                            nm.linf,
                            nm.ref_l2(),
                            nm.rel(),
                            l.floor[q],
                            po
                        )
                        .unwrap();
                        if !limited {
                            hs.push(l.h);
                            es.push(nm.l2());
                            used.push(l.n);
                        }
                    }

                    if region != "inner" {
                        continue; // diagnostic only, declared ungated
                    }
                    let monotone = levels
                        .windows(2)
                        .all(|w| norms(&w[1])[q].l2() < norms(&w[0])[q].l2());
                    let (fit, finest, verdict_s, pass, withheld);
                    if used.len() < MIN_FIT_POINTS {
                        fit = f64::NAN;
                        finest = f64::NAN;
                        pass = false;
                        withheld = true;
                        verdict_s = format!(
                            "WITHHELD (only {} ladder points above {}x the round-off floor)",
                            used.len(),
                            ROUNDOFF_MARGIN
                        );
                    } else {
                        fit = fitted_order(&hs, &es);
                        let k = hs.len();
                        finest = pair_order(hs[k - 2], es[k - 2], hs[k - 1], es[k - 1]);
                        let in_fit = (FITTED_ORDER_MIN..=FITTED_ORDER_MAX).contains(&fit);
                        let in_pair =
                            (FINEST_PAIR_ORDER_MIN..=FINEST_PAIR_ORDER_MAX).contains(&finest);
                        pass = in_fit && in_pair && monotone;
                        withheld = false;
                        verdict_s = if pass {
                            "PASS".into()
                        } else {
                            let mut why = Vec::new();
                            if !in_fit {
                                why.push(format!("fitted {fit:.3} outside [{FITTED_ORDER_MIN}, {FITTED_ORDER_MAX}]"));
                            }
                            if !in_pair {
                                why.push(format!("finest pair {finest:.3} outside [{FINEST_PAIR_ORDER_MIN}, {FINEST_PAIR_ORDER_MAX}]"));
                            }
                            if !monotone {
                                why.push("error not monotone".into());
                            }
                            format!("FAIL ({})", why.join("; "))
                        };
                    }
                    let last = levels.last().unwrap();
                    writeln!(
                        summary,
                        "{},{},{},{:.6},{:.6},{},{:.9e},{:.9e},{},{}",
                        case.id,
                        variant,
                        qname,
                        fit,
                        finest,
                        monotone,
                        norms(last)[q].l2(),
                        norms(last)[q].rel(),
                        used.len(),
                        verdict_s.replace(',', ";")
                    )
                    .unwrap();
                    println!(
                        "  {:<28} {:<13} {:<7} fitted {:>7.3}  finest-pair {:>7.3}  rel {:.3e}  {}",
                        case.id,
                        variant,
                        qname,
                        fit,
                        finest,
                        norms(last)[q].rel(),
                        verdict_s
                    );
                    verdicts.push(Verdict {
                        label: format!("{}/{}/{}", case.id, variant, qname),
                        pass,
                        withheld,
                        detail: format!(
                            "fitted {fit:.4}, finest-pair {finest:.4}, monotone {monotone}, \
                             finest L2 {:.6e} (rel {:.4e})",
                            norms(last)[q].l2(),
                            norms(last)[q].rel()
                        ),
                    });
                }
            }
        }
    }

    std::fs::write(out.join(format!("ladder.{tag}.csv")), &csv).unwrap();
    std::fs::write(out.join(format!("summary.{tag}.csv")), &summary).unwrap();

    let failed: Vec<&Verdict> = verdicts.iter().filter(|v| !v.pass).collect();
    let mut report = String::new();
    for v in &verdicts {
        writeln!(
            report,
            "{:<8} {:<70} {}",
            if v.pass {
                "PASS"
            } else if v.withheld {
                "WITHHELD"
            } else {
                "FAIL"
            },
            v.label,
            v.detail
        )
        .unwrap();
    }
    std::fs::write(out.join(format!("verdicts.{tag}.txt")), &report).unwrap();

    println!("\n{} checks, {} not passing", verdicts.len(), failed.len());
    for v in &failed {
        println!("  {} {}: {}", if v.withheld { "WITHHELD" } else { "FAIL" }, v.label, v.detail);
    }
    println!("wrote {}", out.display());
    if failed.is_empty() {
        println!("\nALL CHECKS PASSED");
    } else if allow_fail {
        println!("\n--allow-fail: exiting 0 so the numbers above can be recorded");
    } else {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reference algebra in `field.rs` against finite differences of itself,
    /// for both fields and both transport models. This is the check that the
    /// thing the operator is compared against is right.
    #[test]
    fn analytic_terms_match_finite_differences() {
        for name in ["trig3d", "taylor_green"] {
            for visc in [Viscosity::Constant(MU_PINNED), Viscosity::Sutherland] {
                let f = Manufactured::by_name(name).unwrap();
                let tr = Transport { visc, gas: GAS };
                let sc = field::self_check(&f, &tr, 8);
                assert!(
                    sc.worst <= SELF_CHECK_TOL,
                    "{name}/{visc:?}: worst {:.3e} on {}",
                    sc.worst,
                    sc.what
                );
            }
        }
    }

    #[test]
    fn taylor_green_is_the_product_form_and_solenoidal() {
        assert!(field::taylor_green_matches_product_form() < 1e-12);
        let f = Manufactured::by_name("taylor_green").unwrap();
        // `∇·u ≡ 0` holds at EVERY point; `∂²u/∂x∂y = −k² cos(kx) sin(ky)` does
        // not — it vanishes on the lines x = ¼L, ¾L and y = 0, ½L, L, so the
        // mixed-derivative claim is about its maximum over the field, which is
        // also what the binary's `mixed-derivatives-live` check measures.
        let mut worst_mixed = 0.0f64;
        for a in 0..5 {
            let x = [0.11 * a as f64, 0.27 * a as f64, 0.5];
            let g = f.grad_vel(x);
            assert!((g[0][0] + g[1][1] + g[2][2]).abs() < 1e-12, "TG must be divergence free");
            worst_mixed = worst_mixed.max(f.vel[0].dd(x, 0, 1).abs());
        }
        assert!(worst_mixed > 1.0, "TG mixed derivative must be live somewhere: {worst_mixed}");
    }

    /// A 16³ level of the cheapest case: the reconstructed divergence is bitwise
    /// `assemble_viscous`'s `rhs`, and the error is already small. Cheap enough
    /// for `cargo test`; the real ladder is the binary.
    #[test]
    fn stencil_variant_is_the_shipped_operator() {
        let c = &cases()[0];
        let l = measure(c, "stencil", 16);
        assert!(l.bitwise_ok && l.bitwise_cells == 16 * 16 * 16);
        assert!(l.inner[0].rel() < 0.2, "mom rel error {:.3e}", l.inner[0].rel());
    }
}
