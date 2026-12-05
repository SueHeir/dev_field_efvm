//! Shared machinery for `bench_stokes_first`: a high-accuracy `erfc` with its
//! own self-check, the moving no-slip wall boundary condition, and small
//! CLI / JSON helpers.
//!
//! Deliberately example-local. Nothing here edits `cfd_solver`, `cfd_boundary`
//! or any other crate: this benchmark measures the shipped viscous operator and
//! the shipped no-slip wall, it does not change them.
//!
//! Provenance: the `erfc`, `MovingNoSlipWall` and the numeric helpers in this
//! file are carried over from `examples/bench_viscous_analytic/common.rs` on
//! branch `auto/cfd-efvm-stokes-couette-viscous-analytic` (commit 93d60a3),
//! the goal that died on wall clock before it could run a ladder. The
//! wall-shear probe from that file is **not** carried over — wall shear is
//! owned by `cfd-efvm-couette-wall-shear-only`, which is still using that
//! directory, which is why this benchmark lives in its own.
#![allow(dead_code)]

use cfd_eos::{Eos, IdealGas};
use cfd_state::{ConsVar, PrimVar};
use field_core::BoundarySide;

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
/// relative and against two closed-form integrals.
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

/// Panics unless this file's `erfc`, and the two integral constants the
/// thickness gate depends on, match independent references.
///
/// The Stokes gate compares the solver against `erfc`, so a wrong `erfc` would
/// silently *become* the "analytic" reference; and the thickness gate compares
/// against `C_DELTA1` / `C_THETA`, which are hand-entered closed forms. Both are
/// therefore checked numerically before any solver number is produced.
///
/// Anchors (exact to the printed digits): `erfc(0) = 1`,
/// `erfc(1/2) = 0.479500122186953479`, `erfc(1) = 0.157299207050285130`,
/// `erfc(2) = 0.004677734981047266`, `erfc(3) = 2.209049699858544e-5`.
/// Plus three identities that depend on no remembered digits:
/// `erfc(-x) + erfc(x) = 2`; `∫₀^∞ erfc(η) dη = 1/√π` (⇒ `C_DELTA1 = 2/√π`);
/// and `∫₀^∞ erfc²(η) dη = (2-√2)/√π` (⇒ `C_THETA = 2(√2-1)/√π`), both by
/// midpoint quadrature out to `η = 10`, where `erfc(10) ≈ 2e-45`.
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

    // Midpoint rule out to η = 10 for both integrals at once.
    let n = 400_000;
    let h = 10.0 / n as f64;
    let (mut i1, mut i2) = (0.0f64, 0.0f64);
    for i in 0..n {
        let e = erfc((i as f64 + 0.5) * h);
        i1 += e;
        i2 += e * e;
    }
    i1 *= h;
    i2 *= h;
    let sqrt_pi = std::f64::consts::PI.sqrt();

    let want1 = 1.0 / sqrt_pi;
    let rel1 = ((i1 - want1) / want1).abs();
    assert!(
        rel1 < 1e-9,
        "∫erfc = {i1:.15e} vs 1/√π = {want1:.15e}, relative {rel1:.3e} — C_DELTA1 is unusable",
    );
    report.push(("erfc_integral_rel_err".into(), rel1));

    let want2 = (2.0 - 2.0_f64.sqrt()) / sqrt_pi;
    let rel2 = ((i2 - want2) / want2).abs();
    assert!(
        rel2 < 1e-9,
        "∫erfc² = {i2:.15e} vs (2-√2)/√π = {want2:.15e}, relative {rel2:.3e} \
         — C_THETA is unusable",
    );
    report.push(("erfc_sq_integral_rel_err".into(), rel2));

    report
}

// ── Moving no-slip adiabatic wall ────────────────────────────────────────────

/// Viscous no-slip adiabatic wall translating in its own plane at velocity
/// `u_wall`. The ghost velocity is the interior velocity reflected **about the
/// wall velocity**, `u_g = 2 u_wall - u_i`, so the face-interpolated velocity is
/// exactly `u_wall`; density and pressure (hence temperature) are copied from
/// the interior, which is the zero-normal-gradient (adiabatic) condition.
///
/// With `u_wall = [0, 0, 0]` this reduces to `cfd_boundary::NoSlipWall` for any
/// state: reflecting all three velocity components leaves the kinetic energy
/// unchanged, so "copy `ρe`" and "copy `p`" coincide. The binary asserts that
/// equivalence at run time ([`assert_reduces_to_noslip`]) rather than in prose.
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

/// The target triple this binary was compiled for, assembled from the `cfg`
/// the compiler itself set.
///
/// Cargo exposes `TARGET` only to build scripts, and this example has none, so
/// the triple is composed rather than read. Every component comes from a
/// compile-time `cfg` of the *target*, not from anything the process observes
/// at run time, so it cannot disagree with the binary that prints it.
///
/// Why a record needs this and not only `arch`: a record audit has to rebuild
/// on the architecture the record declares (round-off differs across targets by
/// far more than a sane threshold absorbs), and `arch` = `"aarch64"` alone does
/// not distinguish `aarch64-apple-darwin` from `aarch64-unknown-linux-gnu`.
pub fn target_triple() -> String {
    let arch = std::env::consts::ARCH;
    let vendor = if cfg!(target_vendor = "apple") {
        "apple"
    } else if cfg!(target_vendor = "pc") {
        "pc"
    } else {
        "unknown"
    };
    // rustc spells the macOS target OS `darwin`, not `macos`.
    let os = if cfg!(target_os = "macos") { "darwin" } else { std::env::consts::OS };
    let env = if cfg!(target_env = "gnu") {
        "-gnu"
    } else if cfg!(target_env = "musl") {
        "-musl"
    } else if cfg!(target_env = "msvc") {
        "-msvc"
    } else {
        ""
    };
    format!("{arch}-{vendor}-{os}{env}")
}

/// Host / target / timestamp provenance block, so no number in this benchmark
/// is reportable without the machine it came from. `MAC_RUN_HOST` is set by
/// `~/projects/fleet/bin/mac-run` on the Mac minis.
pub fn provenance() -> String {
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("BENCH_HOST"))
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".into());
    format!(
        "\"host\": {:?}, \"arch\": {:?}, \"target\": {:?}, \"os\": {:?}, \"profile\": {:?}",
        host,
        std::env::consts::ARCH,
        target_triple(),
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
