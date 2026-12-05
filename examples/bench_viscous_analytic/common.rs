//! Shared machinery for `bench_viscous_analytic`: the moving no-slip wall
//! boundary condition, a ladder-order least-squares fit, and small CLI / JSON
//! helpers.
//!
//! Deliberately example-local. Nothing here edits any `cfd_*` crate. The wall
//! shear itself is **not** computed here — it is read out of the solver's own
//! viscous operator in `couette.rs`, which proves the read is the solver's
//! operator rather than a re-implementation (README Sec. 4).
#![allow(dead_code)]

use cfd_eos::{Eos, IdealGas};
use cfd_state::{ConsVar, PrimVar};
use field_core::BoundarySide;

// ── Moving no-slip adiabatic wall ────────────────────────────────────────────

/// Viscous no-slip adiabatic wall translating in its own plane at velocity
/// `u_wall`. The ghost velocity is the interior velocity reflected **about the
/// wall velocity**, `u_g = 2 u_wall - u_i`, so the velocity linearly
/// interpolated to the wall face is exactly `u_wall`; density and pressure
/// (hence temperature) are copied from the interior, which is the
/// zero-normal-gradient (adiabatic) condition.
///
/// With `u_wall = [0, 0, 0]` this is bit-identical to `cfd_boundary::NoSlipWall`
/// for any state, because reflecting all three velocity components leaves the
/// kinetic energy unchanged, so "copy `ρe`" and "copy `p`" coincide. The binary
/// asserts that equivalence at run time ([`assert_reduces_to_noslip`]) and
/// records the residual in every output file, rather than asserting it in prose.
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
/// conserved component, for a state with all three velocity components non-zero.
/// Returns the worst relative component difference for the record.
///
/// This is gate **B7**: without it the benchmark would be validating a
/// boundary condition that only this example has, and a reader could not tell
/// whether a pass says anything about the shipped wall.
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
/// convergence ladder. Panics on fewer than two points.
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
        s.parse()
            .unwrap_or_else(|_| panic!("--{name} wants a number, got {s:?}"))
    })
}

pub fn arg_usize(name: &str, default: usize) -> usize {
    arg_str(name).map_or(default, |s| {
        s.parse()
            .unwrap_or_else(|_| panic!("--{name} wants an integer, got {s:?}"))
    })
}

pub fn arg_str(name: &str) -> Option<String> {
    let args: Vec<String> = std::env::args().collect();
    let key = format!("--{name}");
    args.iter()
        .position(|a| a == &key)
        .and_then(|i| args.get(i + 1).cloned())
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

/// Host / target / profile provenance, so no number in this benchmark is
/// reportable without the machine it came from.
pub fn provenance() -> String {
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("BENCH_HOST"))
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".into());
    format!(
        "\"host\": {:?}, \"arch\": {:?}, \"os\": {:?}, \"profile\": {:?}",
        host,
        std::env::consts::ARCH,
        std::env::consts::OS,
        if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        }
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
