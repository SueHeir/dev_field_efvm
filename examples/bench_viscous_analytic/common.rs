//! Shared machinery for `bench_viscous_analytic`: a high-accuracy `erfc`, the
//! moving no-slip wall boundary condition, the viscous-stencil wall-shear
//! probe, and small CLI / JSON helpers.
//!
//! Deliberately example-local. Nothing here edits `cfd_solver`; the wall-shear
//! probe reads the solver's own state (including its BC-filled ghost layer) and
//! re-forms the exact terms `viscous_system` forms, so it measures the shipped
//! discretisation rather than a post-hoc finite difference on the interior
//! profile. See README Sec. 4 for why that distinction is subtle in this solver.
#![allow(dead_code)]

use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_state::{ConsVar, PrimVar};
use field_core::{BoundarySide, StructuredMesh};

// ── erfc, to ~1e-15 ──────────────────────────────────────────────────────────

/// Regularised lower incomplete gamma `P(a, x)` by its series (good for
/// `x < a + 1`). Press et al., *Numerical Recipes* 3rd ed. §6.2 (`gser`).
fn gser(a: f64, x: f64) -> f64 {
    let mut ap = a;
    let mut sum = 1.0 / a;
    let mut del = sum;
    for _ in 0..1000 {
        ap += 1.0;
        del *= x / ap;
        sum += del;
        if del.abs() < sum.abs() * 1e-17 {
            break;
        }
    }
    sum * (-x + a * x.ln() - ln_gamma(a)).exp()
}

/// Regularised upper incomplete gamma `Q(a, x)` by the modified Lentz
/// continued fraction (good for `x > a + 1`). *Numerical Recipes* §6.2 (`gcf`).
fn gcf(a: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / FPMIN;
    let mut d = 1.0 / b;
    let mut h = d;
    for i in 1..1000 {
        let an = -(i as f64) * (i as f64 - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b + an / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-17 {
            break;
        }
    }
    (-x + a * x.ln() - ln_gamma(a)).exp() * h
}

/// `ln Γ(x)` by the Lanczos approximation (*Numerical Recipes* §6.1). Only ever
/// called at `a = 1/2`, where `ln Γ(1/2) = ln √π`, so the accuracy requirement
/// is modest; kept general so the two incomplete-gamma branches read as the
/// published algorithm.
fn ln_gamma(x: f64) -> f64 {
    const COF: [f64; 14] = [
        57.1562356658629235,
        -59.5979603554754912,
        14.1360979747417471,
        -0.491913816097620199,
        0.339946499848118887e-4,
        0.465236289270485756e-4,
        -0.983744753048795646e-4,
        0.158088703224912494e-3,
        -0.210264441724104883e-3,
        0.217439618115212643e-3,
        -0.164318106536763890e-3,
        0.844182239838527433e-4,
        -0.261908384015814087e-4,
        0.368991826595316234e-5,
    ];
    let mut y = x;
    let tmp = x + 5.242187500000000;
    let tmp = (x + 0.5) * tmp.ln() - tmp;
    let mut ser = 0.999999999999997092;
    for c in COF {
        y += 1.0;
        ser += c / y;
    }
    tmp + (2.5066282746310005 * ser / x).ln()
}

/// Complementary error function `erfc(x) = 1 - erf(x)`, via
/// `erfc(x) = Q(1/2, x²)` for `x >= 0` and the reflection `erfc(-x) = 2 - erfc(x)`.
/// Verified in [`erfc_self_check`] against five exact anchors to < 1e-14
/// relative and against `∫₀^∞ erfc = 1/√π`.
pub fn erfc(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc(-x);
    }
    if x == 0.0 {
        return 1.0;
    }
    let xx = x * x;
    if xx < 1.5 {
        1.0 - gser(0.5, xx)
    } else {
        gcf(0.5, xx)
    }
}

/// Panics unless this file's `erfc` matches independent reference values. The
/// Stokes gate compares the solver against `erfc`, so a wrong `erfc` would
/// silently become the "analytic" reference; this makes that impossible.
///
/// Anchors (exact to the printed digits): `erfc(0) = 1`,
/// `erfc(1/2) = 0.479500122186953479`, `erfc(1) = 0.157299207050285130`,
/// `erfc(2) = 0.004677734981047266`, `erfc(3) = 2.209049699858544e-5`.
/// Plus two structural identities that depend on no remembered digits:
/// `erfc(-x) + erfc(x) = 2`, and `∫₀^∞ erfc(η) dη = 1/√π` by midpoint
/// quadrature.
pub fn erfc_self_check() -> Vec<(String, f64)> {
    let anchors = [
        (0.0_f64, 1.0_f64),
        (0.5, 0.479_500_122_186_953_48),
        (1.0, 0.157_299_207_050_285_13),
        (2.0, 0.004_677_734_981_047_266),
        (3.0, 2.209_049_699_858_544e-5),
    ];
    let mut report = Vec::new();
    for (x, want) in anchors {
        let got = erfc(x);
        let rel = ((got - want) / want).abs();
        assert!(
            rel < 1e-14,
            "erfc({x}) = {got:.17e}, reference {want:.17e}, relative error {rel:.3e} \
             exceeds 1e-14 — the analytic reference is unusable",
        );
        report.push((format!("erfc({x})_rel_err"), rel));
    }
    // Reflection identity.
    let refl = (erfc(-1.3) + erfc(1.3) - 2.0).abs();
    assert!(refl < 1e-15, "erfc reflection identity off by {refl:.3e}");
    report.push(("erfc_reflection_resid".into(), refl));
    // ∫₀^∞ erfc(η) dη = 1/√π, midpoint rule out to η = 10 (erfc(10) ~ 2e-45).
    let n = 400_000;
    let h = 10.0 / n as f64;
    let integral: f64 = (0..n).map(|i| erfc((i as f64 + 0.5) * h)).sum::<f64>() * h;
    let want = 1.0 / std::f64::consts::PI.sqrt();
    let rel = ((integral - want) / want).abs();
    assert!(
        rel < 1e-9,
        "∫erfc = {integral:.15e} vs 1/√π = {want:.15e}, relative {rel:.3e}",
    );
    report.push(("erfc_integral_rel_err".into(), rel));
    report
}

// ── Moving no-slip adiabatic wall ────────────────────────────────────────────

/// Viscous no-slip adiabatic wall translating in its own plane at velocity
/// `u_wall`. The ghost velocity is the interior velocity reflected **about the
/// wall velocity**, `u_g = 2 u_wall - u_i`, so the face-interpolated velocity is
/// exactly `u_wall`; density and pressure (hence temperature) are copied from
/// the interior, which is the zero-normal-gradient (adiabatic) condition.
///
/// With `u_wall = [0, 0, 0]` this is bit-identical to `cfd_boundary::NoSlipWall`
/// for any state, because reflecting all three components leaves the kinetic
/// energy unchanged, so "copy `ρe`" and "copy `p`" coincide. The binaries assert
/// that equivalence at run time ([`assert_reduces_to_noslip`]) rather than
/// asserting it in prose.
///
/// Example-local on purpose: this benchmark must not change `cfd_boundary` in
/// the same PR. It is the obvious promotion candidate out of this work.
pub struct MovingNoSlipWall {
    pub u_wall: [f64; 3],
}

impl MovingNoSlipWall {
    pub fn new(u: f64, v: f64, w: f64) -> Self {
        Self { u_wall: [u, v, w] }
    }
}

impl cfd_boundary::BoundaryCondition for MovingNoSlipWall {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let p = eos.cons_to_prim(interior);
        eos.prim_to_cons(&PrimVar::new(
            p.rho,
            2.0 * self.u_wall[0] - p.u,
            2.0 * self.u_wall[1] - p.v,
            2.0 * self.u_wall[2] - p.w,
            p.p,
            p.t,
        ))
    }
    fn name(&self) -> &'static str {
        "MovingNoSlipWall"
    }
}

/// Panics unless `MovingNoSlipWall` with a stationary wall reproduces the
/// shipped `cfd_boundary::NoSlipWall` ghost state to `1e-13` relative on every
/// component, for a state with all three velocity components non-zero. Returns
/// the worst relative component difference for the record.
pub fn assert_reduces_to_noslip(gas: &IdealGas) -> f64 {
    use cfd_boundary::{BoundaryCondition, NoSlipWall};
    let eos: &dyn Eos = gas;
    let interior = gas.prim_to_cons(&PrimVar::new(1.7, 3.0, -4.0, 5.0, 90_000.0, 184.3));
    let a = MovingNoSlipWall::new(0.0, 0.0, 0.0).ghost(&interior, BoundarySide::YLo, eos);
    let b = NoSlipWall.ghost(&interior, BoundarySide::YLo, eos);
    let comps = [
        (a.rho, b.rho),
        (a.rho_u, b.rho_u),
        (a.rho_v, b.rho_v),
        (a.rho_w, b.rho_w),
        (a.rho_e, b.rho_e),
    ];
    let worst = comps
        .iter()
        .map(|(x, y)| ((x - y) / y.abs().max(1e-300)).abs())
        .fold(0.0f64, f64::max);
    assert!(
        worst < 1e-13,
        "MovingNoSlipWall(0,0,0) differs from cfd_boundary::NoSlipWall by {worst:.3e} \
         relative — the moving-wall BC is not a strict generalisation of the shipped one",
    );
    worst
}

// ── The solver's own viscous momentum flux at a y face ───────────────────────

/// One y-face viscous momentum flux `τ = μ ∂u/∂y`, re-formed from exactly the
/// terms `cfd_solver::viscous_system` forms at the owner cell `j`.
///
/// `viscous_system` writes the x-momentum RHS as
///
/// ```text
///   μ(T_j) · [ (u_{j+1} - u_j)·inv_hp - (u_j - u_{j-1})·inv_hm ] · inv_hs2
///     = [ τ_{j+1/2} - τ_{j-1/2} ] · inv_hs2 ,
///   τ_{j-1/2} = μ(T_j) · (u_j - u_{j-1}) / (y_j - y_{j-1}) ,
/// ```
///
/// i.e. a **non-conservative Laplacian with cell-centred μ**, not a face flux.
/// `τ_{j-1/2}` above is therefore the momentum flux the shipped operator
/// actually applies as seen from cell `j`, with `u_{j-1}` taken from the
/// solver's BC-filled ghost layer when `j` is the wall-adjacent cell. See
/// README Sec. 4: with `Viscosity::Constant` the cell-centred `μ` makes this
/// unambiguous; under Sutherland `μ(T)` it would not be, which is a real
/// property of the discretisation and is recorded as a finding, not fixed here.
pub struct FaceShear {
    /// y of the face.
    pub y: f64,
    /// `τ = μ ∂u/∂y` through it, as the solver's stencil forms it.
    pub tau: f64,
}

/// Every y-face viscous momentum flux along the column `(im, km)`, lowest face
/// first, as the solver's own stencil forms it from the owner cell above the
/// face. Length `nj + 1`: the two walls plus every interior face.
pub fn column_face_shear<M: StructuredMesh>(
    mesh: &M,
    u_cons: &[ConsVar],
    gas: &IdealGas,
    visc: &Viscosity,
    im: usize,
    km: usize,
) -> Vec<FaceShear> {
    let [_, nj, _] = mesh.dims();
    let ng = mesh.n_ghost();
    let (ir, kr) = (im + ng, km + ng);
    let yc = |jr: usize| mesh.cell_centroid(mesh.idx_raw(ir, jr, kr))[1];
    let vel_x = |jr: usize| {
        let c = mesh.idx_raw(ir, jr, kr);
        u_cons[c].rho_u / u_cons[c].rho
    };
    let temp = |jr: usize| gas.cons_to_prim(&u_cons[mesh.idx_raw(ir, jr, kr)]).t;

    let mut out = Vec::with_capacity(nj + 1);
    // Lower faces of owned cells j = 0..nj, each seen from its owner cell j
    // (which is what the solver's cell-centred μ makes it).
    for j in 0..nj {
        let jr = j + ng;
        let hm = yc(jr) - yc(jr - 1);
        out.push(FaceShear {
            y: 0.5 * (yc(jr) + yc(jr - 1)),
            tau: visc.mu(temp(jr)) * (vel_x(jr) - vel_x(jr - 1)) / hm,
        });
    }
    // Upper face of the topmost owned cell, seen from that same cell.
    let jr = nj - 1 + ng;
    let hp = yc(jr + 1) - yc(jr);
    out.push(FaceShear {
        y: 0.5 * (yc(jr) + yc(jr + 1)),
        tau: visc.mu(temp(jr)) * (vel_x(jr + 1) - vel_x(jr)) / hp,
    });
    out
}

// ── small numerics / CLI / JSON helpers ──────────────────────────────────────

/// Least-squares slope of `log y` against `log x` — the fitted order of a
/// convergence ladder. Panics on fewer than two points or a non-positive value.
pub fn fitted_order(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    assert!(x.len() >= 2, "need >= 2 ladder levels to fit an order");
    let n = x.len() as f64;
    let lx: Vec<f64> = x.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = y.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = (0..x.len()).map(|i| (lx[i] - mx) * (ly[i] - my)).sum();
    let den: f64 = (0..x.len()).map(|i| (lx[i] - mx).powi(2)).sum();
    num / den
}

/// `--flag value` lookup over `std::env::args`, with a default.
pub fn arg_f64(name: &str, default: f64) -> f64 {
    arg_str(name).map_or(default, |s| {
        s.parse().unwrap_or_else(|_| panic!("--{name} wants a number, got {s:?}"))
    })
}

pub fn arg_usize(name: &str, default: usize) -> usize {
    arg_str(name).map_or(default, |s| {
        s.parse().unwrap_or_else(|_| panic!("--{name} wants an integer, got {s:?}"))
    })
}

pub fn arg_str(name: &str) -> Option<String> {
    let args: Vec<String> = std::env::args().collect();
    let key = format!("--{name}");
    args.iter().position(|a| a == &key).and_then(|i| args.get(i + 1).cloned())
}

pub fn has_flag(name: &str) -> bool {
    let key = format!("--{name}");
    std::env::args().any(|a| a == key)
}

/// JSON array of f64 with full round-trip precision.
pub fn jarr(v: &[f64]) -> String {
    let body: Vec<String> = v.iter().map(|x| format!("{x:.17e}")).collect();
    format!("[{}]", body.join(", "))
}

/// Host / target / timestamp provenance block, so no number in this benchmark
/// is reportable without the machine it came from.
pub fn provenance() -> String {
    let host = std::env::var("BENCH_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".into());
    format!(
        "\"host\": {:?}, \"arch\": {:?}, \"os\": {:?}, \"profile\": {:?}",
        host,
        std::env::consts::ARCH,
        std::env::consts::OS,
        if cfg!(debug_assertions) { "debug" } else { "release" }
    )
}

/// Write `body` (without outer braces) as a JSON object to `path`, creating
/// parent directories. Returns the path written.
pub fn write_json(path: &str, body: &str) -> String {
    if let Some(dir) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(dir).expect("cannot create output directory");
    }
    std::fs::write(path, format!("{{\n{body}\n}}\n")).expect("cannot write JSON");
    path.to_string()
}
