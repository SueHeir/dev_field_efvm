//! INDEPENDENT REFERENCE SOLVER for bench_shu_osher — third-order ENO with a
//! Roe flux, written for this benchmark so that gates G4/G5 stop comparing the
//! solver under test against itself.
//!
//! WHAT MAKES IT INDEPENDENT, AND WHAT THAT DOES NOT MEAN
//! ------------------------------------------------------
//! This file links **none** of the crates under test. It has its own mesh, its
//! own ghost cells and boundary conditions, its own equation of state, its own
//! reconstruction, its own Riemann solver and its own time loop, all in this
//! one file against `std` plus `toml` for reading the same `config.toml`. A
//! systematic error in `cfd_muscl`'s limiter, `cfd_flux`'s HLLC, `cfd_eos`'s
//! ideal gas or `field_core`'s mesh therefore cannot cancel between the gated
//! run and this reference, which is exactly what the fine-grid self-reference
//! it replaces could not rule out.
//!
//! It is **not** third-party validation. It was written by the same agent, in
//! the same sitting, from the same textbook algorithms, so a conceptual error
//! shared by both — a wrong sign convention in the Rankine-Hugoniot relations,
//! a misread initial condition — would still cancel. README §8 says this
//! plainly. What this reference does buy is independence of *implementation*
//! and of *numerical method*: different order (3 vs 2), different
//! reconstruction (adaptive-stencil ENO vs minmod-limited MUSCL), different
//! flux (Roe with an entropy fix vs HLLC), different data layout. The two
//! codes are checked against each other and, separately, each against closed
//! form (gates G1/G2/G3 for the solver under test, G11/G12 for this one).
//!
//! THE METHOD
//! ----------
//! * **Reconstruction**: classic ENO of third order (Harten, Engquist, Osher &
//!   Chakravarthy 1987; Shu & Osher 1988/89), via the primitive function. The
//!   cell averages are integrated once to the primitive function H at the cell
//!   interfaces, a four-node stencil is grown around the target interface by
//!   repeatedly taking whichever one-sided extension has the smaller undivided
//!   difference, and the cubic interpolant of H through those four nodes is
//!   differentiated at the interface. That derivative is the third-order point
//!   value of the reconstructed variable. Because the four candidate
//!   differences at each growth step share an order and a mesh spacing, the
//!   selection reduces to comparing undivided differences of the cell averages.
//! * **Characteristic-wise**, not component-wise: at each interface the cell
//!   averages in the stencil are projected onto the left eigenvectors of the
//!   Roe-averaged flux Jacobian, each characteristic field is reconstructed on
//!   its own adaptive stencil, and the result is projected back. Doing ENO
//!   component-wise on a Mach 3 shock reintroduces the oscillations the
//!   adaptive stencil exists to avoid.
//! * **Flux**: Roe, with Harten's entropy fix on the acoustic fields. (Shu &
//!   Osher's own scheme in the source paper is "ENO-RF-3" — ENO with the Roe
//!   flux at third order — which is why this family was chosen.)
//! * **Time**: the third-order SSP ("TVD") Runge-Kutta of Shu & Osher. This is
//!   the one ingredient shared in *form* with the solver under test, which also
//!   uses SSP-RK3; it is a three-line formula, not a code path, and it is
//!   written out below rather than called.
//!
//! USAGE
//! -----
//!   shu_osher_eno3 <config.toml> --case <N> [--out-dir D] [--max-secs S]
//!       Runs the paper's Example 8 on N cells and writes D/eno3_N<N>.csv
//!       (x,rho,u,p per cell) and D/eno3_N<N>.json. Writes NO verdict. A run
//!       that hits the wall-clock cap writes nothing, records
//!       stop_reason = "wall_clock_cap" and exits 3 — same contract as the
//!       benchmark's own runner, so a truncated reference cannot be gated
//!       against by accident.
//!
//!   shu_osher_eno3 <config.toml> --order-test [--ref-dir R]
//!       Formal order of accuracy on a smooth problem with an exact solution:
//!       a pure entropy wave (rho = 1 + 0.2 sin(pi x), u = 1, p = 1) advected
//!       one period on a periodic domain. Writes R/eno3_order_test.json with
//!       the L1 and Linf errors per resolution and NO verdict; gate G11 reads
//!       it and fits the order.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use toml::Value;

// ─── Config (same file the benchmark reads; nothing is duplicated by hand) ──

struct Config(Value);

impl Config {
    fn load(path: &Path) -> Self {
        let s = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
        Config(s.parse::<Value>().expect("config.toml is not valid TOML"))
    }
    fn at(&self, dotted: &str) -> &Value {
        let mut v = &self.0;
        for k in dotted.split('.') {
            v = v.get(k).unwrap_or_else(|| panic!("config key {dotted} is missing"));
        }
        v
    }
    fn f(&self, dotted: &str) -> f64 {
        self.at(dotted).as_float().unwrap_or_else(|| {
            self.at(dotted).as_integer().map(|i| i as f64).expect("config value is not a number")
        })
    }
}

// ─── Gas dynamics, written out here rather than imported ────────────────────

type U3 = [f64; 3];

#[inline]
fn prim(u: &U3, gamma: f64) -> (f64, f64, f64) {
    let rho = u[0];
    let v = u[1] / rho;
    let p = (gamma - 1.0) * (u[2] - 0.5 * rho * v * v);
    (rho, v, p)
}

#[inline]
fn cons(rho: f64, v: f64, p: f64, gamma: f64) -> U3 {
    [rho, rho * v, p / (gamma - 1.0) + 0.5 * rho * v * v]
}

#[inline]
fn phys_flux(u: &U3, gamma: f64) -> U3 {
    let (_, v, p) = prim(u, gamma);
    [u[1], u[1] * v + p, (u[2] + p) * v]
}

/// Roe-averaged eigen-system of the 1-D Euler flux Jacobian between two states.
/// Returns (eigenvalues, right eigenvectors as rows, left eigenvectors as rows).
struct Eig {
    lam: [f64; 3],
    r: [U3; 3],
    l: [U3; 3],
    u: f64,
    a: f64,
}

fn roe_eig(ul: &U3, ur: &U3, gamma: f64) -> Eig {
    let (rl, vl, pl) = prim(ul, gamma);
    let (rr, vr, pr) = prim(ur, gamma);
    let hl = (ul[2] + pl) / rl; // total enthalpy
    let hr = (ur[2] + pr) / rr;
    let sl = rl.sqrt();
    let sr = rr.sqrt();
    let u = (sl * vl + sr * vr) / (sl + sr);
    let h = (sl * hl + sr * hr) / (sl + sr);
    let a2 = (gamma - 1.0) * (h - 0.5 * u * u);
    assert!(a2 > 0.0, "Roe average has non-positive sound speed squared: {a2}");
    let a = a2.sqrt();
    let lam = [u - a, u, u + a];
    let r = [
        [1.0, u - a, h - u * a],
        [1.0, u, 0.5 * u * u],
        [1.0, u + a, h + u * a],
    ];
    // L = R^{-1}, standard closed form with b1 = (gamma-1)/a^2, b2 = b1 u^2/2.
    let b1 = (gamma - 1.0) / a2;
    let b2 = 0.5 * b1 * u * u;
    let m = u / a;
    let l = [
        [0.5 * (b2 + m), -0.5 * (b1 * u + 1.0 / a), 0.5 * b1],
        [1.0 - b2, b1 * u, -b1],
        [0.5 * (b2 - m), -0.5 * (b1 * u - 1.0 / a), 0.5 * b1],
    ];
    Eig { lam, r, l, u, a }
}

// ─── Third-order ENO reconstruction ─────────────────────────────────────────

/// Derivative of the cubic through four equispaced nodes, evaluated AT node
/// `q`, times 6h: rows are q = 0..3. These are the standard four-point
/// first-derivative weights; applied to the primitive function H they give the
/// third-order point value of the reconstructed variable at that interface.
const DCUBIC: [[f64; 4]; 4] = [
    [-11.0, 18.0, -9.0, 2.0],
    [-2.0, -3.0, 6.0, -1.0],
    [1.0, -6.0, 3.0, 2.0],
    [-2.0, 9.0, -18.0, 11.0],
];

/// Undivided difference of order `m - 1` over the `m` consecutive cells
/// starting at `s`. Only m = 2 and m = 3 are needed.
#[inline]
fn undiv(w: &[f64], s: usize, m: usize) -> f64 {
    match m {
        2 => w[s + 1] - w[s],
        3 => w[s + 2] - 2.0 * w[s + 1] + w[s],
        _ => unreachable!("ENO3 grows the stencil exactly twice"),
    }
}

/// Grow a three-cell ENO stencil outward from cell `c`, always taking the
/// extension with the smaller undivided difference. Returns the leftmost cell.
#[inline]
fn eno3_stencil(w: &[f64], c: usize) -> usize {
    let (mut a, mut b) = (c, c);
    for _ in 0..2 {
        let order = b - a + 2;
        let dl = undiv(w, a - 1, order).abs();
        let dr = undiv(w, a, order).abs();
        // Ties go left, which only matters on exactly symmetric data.
        if dl <= dr {
            a -= 1;
        } else {
            b += 1;
        }
    }
    a
}

/// Third-order point value at the interface `c + 1/2` (the right face of cell
/// `c`), from the stencil grown out of cell `c`: the left-biased state.
fn eno3_right_face(w: &[f64], c: usize) -> f64 {
    let a = eno3_stencil(w, c);
    eno3_eval(w, a, c + 1 - a)
}

/// Third-order point value at the interface `c - 1/2` (the left face of cell
/// `c`), from the stencil grown out of cell `c`: the right-biased state.
fn eno3_left_face(w: &[f64], c: usize) -> f64 {
    let a = eno3_stencil(w, c);
    eno3_eval(w, a, c - a)
}

/// Differentiate the cubic interpolant of the primitive function, built on the
/// four interfaces bounding cells `a..a+2`, at node `q`. The mesh spacing
/// cancels: H is dx times the running sum of cell averages and the derivative
/// weights carry 1/(6 dx).
#[inline]
fn eno3_eval(w: &[f64], a: usize, q: usize) -> f64 {
    let s = [0.0, w[a], w[a] + w[a + 1], w[a] + w[a + 1] + w[a + 2]];
    let d = &DCUBIC[q];
    (d[0] * s[0] + d[1] * s[1] + d[2] * s[2] + d[3] * s[3]) / 6.0
}

// ─── Roe flux with Harten's entropy fix ─────────────────────────────────────

/// Fraction of (|u| + a) below which an acoustic eigenvalue is smoothed. The
/// entropy field of this problem advects at u2 = 2.63 against |u| + a = 4.57,
/// so the fix never touches the wave the benchmark measures; it exists only to
/// stop the Roe flux admitting an expansion shock at the sonic point that sits
/// between the shock and the quiescent gas ahead of it.
const ENTROPY_FIX_FRACTION: f64 = 0.05;

fn roe_flux(ul: &U3, ur: &U3, gamma: f64) -> U3 {
    let e = roe_eig(ul, ur, gamma);
    let du = [ur[0] - ul[0], ur[1] - ul[1], ur[2] - ul[2]];
    let fl = phys_flux(ul, gamma);
    let fr = phys_flux(ur, gamma);
    let delta = ENTROPY_FIX_FRACTION * (e.u.abs() + e.a);
    let mut f = [0.0; 3];
    for k in 0..3 {
        let alpha: f64 = (0..3).map(|j| e.l[k][j] * du[j]).sum();
        let lam = e.lam[k];
        let absl = if k != 1 && lam.abs() < delta {
            0.5 * (lam * lam / delta + delta)
        } else {
            lam.abs()
        };
        for j in 0..3 {
            f[j] -= 0.5 * absl * alpha * e.r[k][j];
        }
    }
    for j in 0..3 {
        f[j] += 0.5 * (fl[j] + fr[j]);
    }
    f
}

// ─── The solver ─────────────────────────────────────────────────────────────

const NG: usize = 4;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Bc {
    /// Fixed supersonic inflow on the left, zero-gradient on the right.
    ShockTube,
    Periodic,
}

struct Grid {
    n: usize,
    dx: f64,
    u: Vec<U3>,
    bc: Bc,
    inflow: U3,
    gamma: f64,
}

impl Grid {
    fn apply_bc(&mut self) {
        let n = self.n;
        match self.bc {
            Bc::ShockTube => {
                for g in 0..NG {
                    self.u[g] = self.inflow;
                    self.u[NG + n + g] = self.u[NG + n - 1];
                }
            }
            Bc::Periodic => {
                for g in 0..NG {
                    self.u[g] = self.u[NG + n - NG + g];
                    self.u[NG + n + g] = self.u[NG + g];
                }
            }
        }
    }

    fn max_wave_speed(&self) -> f64 {
        let mut s: f64 = 0.0;
        for i in 0..self.n {
            let (rho, v, p) = prim(&self.u[NG + i], self.gamma);
            assert!(rho > 0.0 && p > 0.0, "non-positive state in the reference solver");
            s = s.max(v.abs() + (self.gamma * p / rho).sqrt());
        }
        s
    }

    /// Right-hand side -(1/dx) (F_{i+1/2} - F_{i-1/2}) for every real cell.
    fn rhs(&self, out: &mut [U3], scratch: &mut Scratch) {
        let n = self.n;
        let g = self.gamma;
        // Faces i + 1/2 for i = -1 .. n-1, in array terms j = NG-1 .. NG+n-1.
        for j in (NG - 1)..(NG + n) {
            let e = roe_eig(&self.u[j], &self.u[j + 1], g);
            // Project the five cells of the widest possible stencil onto each
            // characteristic field, reconstruct each on its own ENO stencil,
            // then project back. Local index 2 is cell j, index 3 is cell j+1.
            let mut um: U3 = [0.0; 3];
            let mut up: U3 = [0.0; 3];
            for k in 0..3 {
                for (lc, w) in scratch.w.iter_mut().enumerate() {
                    let cell = &self.u[j - 2 + lc];
                    *w = e.l[k][0] * cell[0] + e.l[k][1] * cell[1] + e.l[k][2] * cell[2];
                }
                let wm = eno3_right_face(&scratch.w, 2);
                let wp = eno3_left_face(&scratch.w, 3);
                for c in 0..3 {
                    um[c] += wm * e.r[k][c];
                    up[c] += wp * e.r[k][c];
                }
            }
            scratch.f[j - (NG - 1)] = roe_flux(&um, &up, g);
        }
        for i in 0..n {
            let fl = &scratch.f[i];
            let fr = &scratch.f[i + 1];
            for c in 0..3 {
                out[i][c] = -(fr[c] - fl[c]) / self.dx;
            }
        }
    }
}

struct Scratch {
    /// Six local characteristic cell averages: cells j-2 .. j+3.
    w: [f64; 6],
    f: Vec<U3>,
}

struct RunResult {
    x: Vec<f64>,
    rho: Vec<f64>,
    u: Vec<f64>,
    p: Vec<f64>,
    steps: u64,
    t_final: f64,
    min_rho: f64,
    min_p: f64,
    wall_s: f64,
    stop_reason: &'static str,
}

/// Advance to `t_end` with SSP-RK3, landing exactly on it.
fn integrate(gr: &mut Grid, cfl: f64, t_end: f64, max_secs: f64, lo: f64) -> RunResult {
    let n = gr.n;
    let mut scratch = Scratch { w: [0.0; 6], f: vec![[0.0; 3]; n + 1] };
    let mut k = vec![[0.0f64; 3]; n];
    // U^n, kept for the whole step: SSP-RK3 needs it in stages 2 and 3.
    let mut un = vec![[0.0f64; 3]; n];
    let mut t = 0.0;
    let mut steps = 0u64;
    let mut min_rho = f64::INFINITY;
    let mut min_p = f64::INFINITY;
    let t0 = std::time::Instant::now();
    let mut stop_reason = "reached_t_final";

    macro_rules! record {
        () => {
            for i in 0..n {
                let (rho, _, p) = prim(&gr.u[NG + i], gr.gamma);
                min_rho = min_rho.min(rho);
                min_p = min_p.min(p);
            }
        };
    }
    record!();

    while t < t_end - 1e-15 {
        if max_secs > 0.0 && t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_clock_cap";
            break;
        }
        gr.apply_bc();
        let dt = (cfl * gr.dx / gr.max_wave_speed()).min(t_end - t);
        un.copy_from_slice(&gr.u[NG..NG + n]);

        // SSP-RK3 (Shu & Osher 1988), written out rather than called:
        //   U1 = Un + dt L(Un)
        //   U2 = 3/4 Un + 1/4 (U1 + dt L(U1))
        //   Un+1 = 1/3 Un + 2/3 (U2 + dt L(U2))
        gr.rhs(&mut k, &mut scratch);
        for i in 0..n {
            for c in 0..3 {
                gr.u[NG + i][c] = un[i][c] + dt * k[i][c];
            }
        }
        gr.apply_bc();
        gr.rhs(&mut k, &mut scratch);
        for i in 0..n {
            for c in 0..3 {
                gr.u[NG + i][c] =
                    0.75 * un[i][c] + 0.25 * (gr.u[NG + i][c] + dt * k[i][c]);
            }
        }
        gr.apply_bc();
        gr.rhs(&mut k, &mut scratch);
        for i in 0..n {
            for c in 0..3 {
                gr.u[NG + i][c] = (1.0 / 3.0) * un[i][c]
                    + (2.0 / 3.0) * (gr.u[NG + i][c] + dt * k[i][c]);
            }
        }

        t += dt;
        steps += 1;
        record!();
    }
    let wall_s = t0.elapsed().as_secs_f64();
    let (mut x, mut rho, mut u, mut p) = (vec![], vec![], vec![], vec![]);
    for i in 0..n {
        let (r, v, pr) = prim(&gr.u[NG + i], gr.gamma);
        x.push(lo + (i as f64 + 0.5) * gr.dx);
        rho.push(r);
        u.push(v);
        p.push(pr);
    }
    RunResult { x, rho, u, p, steps, t_final: t, min_rho, min_p, wall_s, stop_reason }
}

// ─── The paper's Example 8 ──────────────────────────────────────────────────

fn run_shu_osher(cfg: &Config, n: usize, max_secs: f64) -> RunResult {
    let gamma = cfg.f("problem.gamma");
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let dx = (hi - lo) / n as f64;
    let (rho_l, u_l, p_l) =
        (cfg.f("problem.rho_left"), cfg.f("problem.u_left"), cfg.f("problem.p_left"));
    let (rho_m, eps, k_up, p_r) = (
        cfg.f("problem.rho_right_mean"),
        cfg.f("problem.rho_right_eps"),
        cfg.f("problem.rho_right_k"),
        cfg.f("problem.p_right"),
    );
    let x0 = cfg.f("problem.x_shock_initial");

    // Cell AVERAGES of the initial condition, not point values: the pre-shock
    // sine is integrated exactly over each cell, so the initial data is
    // second-order-consistent with a finite-volume scheme at every resolution
    // and the reference is not handed a different problem than the gated run.
    // (The gated run initialises from point values; at the reference's
    // resolutions the difference is O(dx^2 k^2/24) = 4e-6 at N = 1600 and is
    // in the pre-shock field, which both codes then hold frozen exactly.)
    let inflow = cons(rho_l, u_l, p_l, gamma);
    let mut u = vec![[0.0f64; 3]; n + 2 * NG];
    for i in 0..n {
        let xl = lo + i as f64 * dx;
        let xr = xl + dx;
        let cell = if xr <= x0 {
            cons(rho_l, u_l, p_l, gamma)
        } else if xl >= x0 {
            // (1/dx) int (rho_m + eps sin(k x)) dx = rho_m - eps (cos k xr - cos k xl)/(k dx)
            let bar = rho_m - eps * ((k_up * xr).cos() - (k_up * xl).cos()) / (k_up * dx);
            cons(bar, 0.0, p_r, gamma)
        } else {
            // The one cell the discontinuity falls in: a conservative average
            // of the two states. x0 = -4 is a cell face for every N in this
            // benchmark's ladder, so in practice this branch is never taken.
            let fl = (x0 - xl) / dx;
            let left = cons(rho_l, u_l, p_l, gamma);
            let bar = rho_m - eps * ((k_up * xr).cos() - (k_up * x0).cos()) / (k_up * (xr - x0));
            let right = cons(bar, 0.0, p_r, gamma);
            [
                fl * left[0] + (1.0 - fl) * right[0],
                fl * left[1] + (1.0 - fl) * right[1],
                fl * left[2] + (1.0 - fl) * right[2],
            ]
        };
        u[NG + i] = cell;
    }
    let mut gr = Grid { n, dx, u, bc: Bc::ShockTube, inflow, gamma };
    gr.apply_bc();
    integrate(&mut gr, cfg.f("run.cfl"), cfg.f("problem.t_reference"), max_secs, lo)
}

// ─── Formal order of accuracy on a smooth problem ───────────────────────────

/// A pure entropy wave: rho = 1 + 0.2 sin(pi x), u = 1, p = 1 on a periodic
/// [0, 2], advected for exactly one period. The exact solution at t = 2 is the
/// initial condition, so the error is unambiguous and needs no reference run.
fn order_test(gamma: f64, cfl: f64, n: usize) -> (f64, f64) {
    let (lo, hi) = (0.0, 2.0);
    let dx = (hi - lo) / n as f64;
    let kk = std::f64::consts::PI;
    let exact_bar = |i: usize| {
        let xl = lo + i as f64 * dx;
        let xr = xl + dx;
        1.0 - 0.2 * ((kk * xr).cos() - (kk * xl).cos()) / (kk * dx)
    };
    let mut u = vec![[0.0f64; 3]; n + 2 * NG];
    for i in 0..n {
        u[NG + i] = cons(exact_bar(i), 1.0, 1.0, gamma);
    }
    let mut gr = Grid { n, dx, u, bc: Bc::Periodic, inflow: [0.0; 3], gamma };
    gr.apply_bc();
    let r = integrate(&mut gr, cfl, 2.0, 0.0, lo);
    let mut l1 = 0.0;
    let mut linf: f64 = 0.0;
    for i in 0..n {
        let e = (r.rho[i] - exact_bar(i)).abs();
        l1 += e * dx;
        linf = linf.max(e);
    }
    (l1 / (hi - lo), linf)
}

// ─── Output (raw numbers only; no verdicts anywhere in this file) ───────────

fn host() -> String {
    std::process::Command::new("hostname")
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".into())
}

fn write_case(dir: &Path, stem: &str, n: usize, r: &RunResult, cfg: &Config) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let mut csv = String::from("x,rho,u,p\n");
    for i in 0..r.x.len() {
        let _ = writeln!(csv, "{:.16e},{:.16e},{:.16e},{:.16e}", r.x[i], r.rho[i], r.u[i], r.p[i]);
    }
    std::fs::write(dir.join(format!("{stem}.csv")), csv).expect("cannot write case csv");
    let mut j = String::from("{\n");
    let _ = writeln!(j, "  \"scheme\": \"eno3_rk3_roe_characteristic\",");
    let _ = writeln!(j, "  \"independent_of\": \"cfd_muscl, cfd_flux, cfd_eos, field_core\",");
    let _ = writeln!(j, "  \"n\": {n},");
    let _ = writeln!(j, "  \"cfl\": {},", cfg.f("run.cfl"));
    let _ = writeln!(j, "  \"gamma\": {},", cfg.f("problem.gamma"));
    let _ = writeln!(j, "  \"eps\": {},", cfg.f("problem.rho_right_eps"));
    let _ = writeln!(j, "  \"steps\": {},", r.steps);
    let _ = writeln!(j, "  \"t_reference\": {:.17e},", cfg.f("problem.t_reference"));
    let _ = writeln!(j, "  \"t_final\": {:.17e},", r.t_final);
    let _ = writeln!(j, "  \"stop_reason\": \"{}\",", r.stop_reason);
    let _ = writeln!(j, "  \"min_rho\": {:.10e},", r.min_rho);
    let _ = writeln!(j, "  \"min_p\": {:.10e},", r.min_p);
    let _ = writeln!(j, "  \"positivity_violation\": {},", r.min_rho <= 0.0 || r.min_p <= 0.0);
    let _ = writeln!(j, "  \"wall_seconds\": {:.3},", r.wall_s);
    let _ = writeln!(j, "  \"host\": \"{}\"", host());
    j.push_str("}\n");
    std::fs::write(dir.join(format!("{stem}.json")), j).expect("cannot write case json");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| args.iter().any(|a| a == name);
    let opt = |name: &str| -> Option<String> {
        args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned()
    };
    let cfg_path = args
        .get(1)
        .filter(|a| !a.starts_with("--"))
        .cloned()
        .unwrap_or_else(|| "examples/bench_shu_osher/config.toml".into());
    let cfg = Config::load(Path::new(&cfg_path));
    let base = PathBuf::from("examples/bench_shu_osher");
    let out_dir =
        PathBuf::from(opt("--out-dir").unwrap_or_else(|| base.join("out").to_string_lossy().into()));
    let ref_dir = PathBuf::from(
        opt("--ref-dir").unwrap_or_else(|| base.join("reference").to_string_lossy().into()),
    );

    if flag("--order-test") {
        let gamma = cfg.f("problem.gamma");
        let cfl = cfg.f("run.cfl");
        let ns = [40usize, 80, 160, 320];
        let mut j = String::from("{\n");
        let _ = writeln!(
            j,
            "  \"problem\": \"pure entropy wave rho = 1 + 0.2 sin(pi x), u = 1, p = 1, periodic [0,2], one period to t = 2\","
        );
        let _ = writeln!(j, "  \"scheme\": \"eno3_rk3_roe_characteristic\",");
        let _ = writeln!(j, "  \"cfl\": {cfl},");
        let _ = writeln!(j, "  \"n\": [{}],", ns.map(|n| n.to_string()).join(", "));
        let mut l1s = vec![];
        let mut lis = vec![];
        for n in ns {
            let (l1, li) = order_test(gamma, cfl, n);
            println!("order-test N={n}: L1={l1:.6e} Linf={li:.6e}");
            l1s.push(format!("{l1:.10e}"));
            lis.push(format!("{li:.10e}"));
        }
        let _ = writeln!(j, "  \"l1\": [{}],", l1s.join(", "));
        let _ = writeln!(j, "  \"linf\": [{}],", lis.join(", "));
        let _ = writeln!(j, "  \"host\": \"{}\"", host());
        j.push_str("}\n");
        std::fs::create_dir_all(&ref_dir).expect("cannot create reference directory");
        std::fs::write(ref_dir.join("eno3_order_test.json"), j).expect("cannot write order test");
        println!("wrote {}/eno3_order_test.json", ref_dir.display());
        return;
    }

    let Some(n) = opt("--case") else {
        eprintln!(
            "usage: shu_osher_eno3 [config.toml] --case <N> [--out-dir D] [--max-secs S]\n\
             \x20      shu_osher_eno3 [config.toml] --order-test [--ref-dir R]"
        );
        std::process::exit(64);
    };
    let n: usize = n.parse().expect("--case takes a cell count");
    let max_secs: f64 = opt("--max-secs").map(|s| s.parse().expect("--max-secs")).unwrap_or(3600.0);
    let r = run_shu_osher(&cfg, n, max_secs);
    let stem = format!("eno3_N{n}");
    if r.stop_reason == "reached_t_final" {
        write_case(&out_dir, &stem, n, &r, &cfg);
    }
    println!(
        "eno3 N={n}: steps={} t_final={:.6} stop={} wall={:.1}s min_rho={:.4e} min_p={:.4e} host={}",
        r.steps, r.t_final, r.stop_reason, r.wall_s, r.min_rho, r.min_p, host()
    );
    if r.stop_reason != "reached_t_final" {
        println!(
            "INCOMPLETE: stop_reason = {} (not a PASS); wrote no {stem}.csv and no {stem}.json",
            r.stop_reason
        );
        std::process::exit(3);
    }
}
