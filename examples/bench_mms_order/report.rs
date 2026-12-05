//! Error norms, observed order of accuracy, the asymptotic-range check, the
//! declared-band verdict, and CSV emission. Shared by the periodic uniform-mesh
//! driver (`main.rs`) and the p4est forest/MPI driver (`forest_main.rs`).
//!
//! Norm definitions follow Roy2004MMS Eq. (13) (discrete L2 and L∞ of the
//! discretization error) with the L1 norm added, and are volume-weighted so the
//! same code is correct on the adaptive forest, where cells differ in size. On a
//! uniform mesh the weights are constant and these reduce exactly to Roy's.
//!
//! Observed order is Roy2004MMS Eq. (14): `p_k = ln(L_{k+1}/L_k) / ln(r)`.

// Some items are used only by `forest_main.rs` or only read back by `sweep.py`.
#![allow(dead_code)]

use cfd_state::ConsVar;

pub const VARS: [&str; 4] = ["rho", "rho_u", "rho_v", "rho_e"];
pub const NORMS: [&str; 3] = ["l1", "l2", "linf"];

#[inline]
pub fn component(u: &ConsVar, i: usize) -> f64 {
    match i {
        0 => u.rho,
        1 => u.rho_u,
        2 => u.rho_v,
        _ => u.rho_e,
    }
}

/// The additive/max parts of an [`Acc`], for cross-rank reduction.
#[derive(Clone, Copy, Debug, Default)]
pub struct AccRaw {
    pub vol: f64,
    pub cells: usize,
    pub sum_abs: [f64; 4],
    pub sum_sq: [f64; 4],
    pub max_abs: [f64; 4],
    pub scale: [f64; 4],
}

/// Volume-weighted norm accumulator over one region of one mesh level.
#[derive(Clone, Debug, Default)]
pub struct Acc {
    vol: f64,
    cells: usize,
    sum_abs: [f64; 4],
    sum_sq: [f64; 4],
    max_abs: [f64; 4],
    /// Volume-weighted mean |exact| per variable, for normalizing the plots.
    scale: [f64; 4],
}

impl Acc {
    pub fn add(&mut self, err: &ConsVar, exact: &ConsVar, vol: f64) {
        self.vol += vol;
        self.cells += 1;
        for i in 0..4 {
            let e = component(err, i).abs();
            self.sum_abs[i] += e * vol;
            self.sum_sq[i] += e * e * vol;
            self.max_abs[i] = self.max_abs[i].max(e);
            self.scale[i] += component(exact, i).abs() * vol;
        }
    }
    pub fn cells(&self) -> usize {
        self.cells
    }

    /// Raw (un-normalized) accumulators, so an MPI driver can sum/max them
    /// across ranks before forming the norms. Reducing the *norms* instead would
    /// be wrong: L1/L2 are volume-weighted means, not additive.
    pub fn raw(&self) -> AccRaw {
        AccRaw {
            vol: self.vol,
            cells: self.cells,
            sum_abs: self.sum_abs,
            sum_sq: self.sum_sq,
            max_abs: self.max_abs,
            scale: self.scale,
        }
    }
    pub fn from_raw(r: AccRaw) -> Acc {
        Acc {
            vol: r.vol,
            cells: r.cells,
            sum_abs: r.sum_abs,
            sum_sq: r.sum_sq,
            max_abs: r.max_abs,
            scale: r.scale,
        }
    }
    /// `[var][norm]` with norm order (L1, L2, L∞).
    pub fn norms(&self) -> [[f64; 3]; 4] {
        let inv = if self.vol > 0.0 { 1.0 / self.vol } else { 0.0 };
        let mut out = [[0.0; 3]; 4];
        for (i, o) in out.iter_mut().enumerate() {
            *o = [self.sum_abs[i] * inv, (self.sum_sq[i] * inv).sqrt(), self.max_abs[i]];
        }
        out
    }
    pub fn scales(&self) -> [f64; 4] {
        let inv = if self.vol > 0.0 { 1.0 / self.vol } else { 0.0 };
        [
            self.scale[0] * inv,
            self.scale[1] * inv,
            self.scale[2] * inv,
            self.scale[3] * inv,
        ]
    }
}

/// One mesh level's results.
#[derive(Clone, Debug)]
pub struct Level {
    /// Nominal resolution label (cells across the domain at the base level).
    pub n: usize,
    /// Representative cell size used for the order fit.
    pub h: f64,
    pub n_cells: usize,
    pub steps: u64,
    pub t_final: f64,
    /// Final RHS L2 norm over the energy equation, normalized by its value at
    /// `t = 0` — the "how far did the transient relax" diagnostic Roy2004MMS
    /// reports as the steady-state residual history.
    pub residual_ratio: f64,
    pub full: Acc,
    /// `None` when the region is not meaningful (forest: a fixed margin cannot
    /// exclude the interior refinement seam).
    pub interior: Option<Acc>,
}

/// Observed orders between consecutive levels, coarse → fine.
/// `orders[i] = log_r(err[i] / err[i+1])`, so `orders.last()` is the finest pair.
pub fn observed_orders(errs: &[f64], r: f64) -> Vec<f64> {
    (0..errs.len().saturating_sub(1))
        .map(|i| {
            if errs[i] > 0.0 && errs[i + 1] > 0.0 {
                (errs[i] / errs[i + 1]).ln() / r.ln()
            } else {
                f64::NAN
            }
        })
        .collect()
}

/// Least-squares slope of `ln(err)` against `ln(h)` over the given levels — a
/// whole-ladder order, reported alongside the pairwise ones.
pub fn fitted_order(hs: &[f64], errs: &[f64]) -> f64 {
    let pts: Vec<(f64, f64)> = hs
        .iter()
        .zip(errs)
        .filter(|(_, &e)| e > 0.0)
        .map(|(&h, &e)| (h.ln(), e.ln()))
        .collect();
    let m = pts.len() as f64;
    if m < 2.0 {
        return f64::NAN;
    }
    let sx: f64 = pts.iter().map(|p| p.0).sum();
    let sy: f64 = pts.iter().map(|p| p.1).sum();
    let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
    let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
    (m * sxy - sx * sy) / (m * sxx - sx * sx)
}

// ─── Declared bands (bands.toml) ─────────────────────────────────────────────

#[derive(Debug, serde::Deserialize)]
pub struct Global {
    pub margin: f64,
    pub refinement_ratio: f64,
    pub error_floor_rel: f64,
}

#[derive(Debug, serde::Deserialize)]
pub struct PathBand {
    pub id: String,
    pub title: String,
    pub formal_order: f64,
    pub asym_tol: f64,
    pub interior_l1: Option<[f64; 2]>,
    pub interior_l2: Option<[f64; 2]>,
    pub interior_linf: Option<[f64; 2]>,
    pub full_l1: [f64; 2],
    pub full_l2: [f64; 2],
    pub full_linf: [f64; 2],
}

impl PathBand {
    pub fn band(&self, region: &str, norm: usize) -> Option<[f64; 2]> {
        match (region, norm) {
            ("full", 0) => Some(self.full_l1),
            ("full", 1) => Some(self.full_l2),
            ("full", 2) => Some(self.full_linf),
            ("interior", 0) => self.interior_l1,
            ("interior", 1) => self.interior_l2,
            ("interior", 2) => self.interior_linf,
            _ => None,
        }
    }
}

#[derive(Debug, serde::Deserialize)]
pub struct RankInvariance {
    pub ranks: Vec<usize>,
    pub order_tol: f64,
}

#[derive(Debug, serde::Deserialize)]
pub struct Bands {
    pub global: Global,
    #[serde(rename = "path")]
    pub paths: Vec<PathBand>,
    pub rank_invariance: RankInvariance,
}

impl Bands {
    pub fn load(path: &str) -> Bands {
        let text = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read declared bands {path}: {e}"));
        toml::from_str(&text).unwrap_or_else(|e| panic!("cannot parse {path}: {e}"))
    }
    pub fn path(&self, id: &str) -> &PathBand {
        self.paths
            .iter()
            .find(|p| p.id == id)
            .unwrap_or_else(|| panic!("no declared band for path '{id}' in bands.toml"))
    }
}

// ─── Verdict ─────────────────────────────────────────────────────────────────

#[derive(Debug, Clone)]
pub struct Check {
    pub region: &'static str,
    pub var: &'static str,
    pub norm: &'static str,
    pub finest_order: f64,
    pub prev_order: f64,
    pub fitted: f64,
    pub band: [f64; 2],
    pub asym_delta: f64,
    pub asym_tol: f64,
    pub monotone: bool,
    /// The finest-level error is above the round-off floor, so the order fit is
    /// measuring discretization error and not machine noise.
    pub above_floor: bool,
    pub pass: bool,
}

/// Evaluate every gated (region, variable, norm) triple of one path against the
/// declared band. Returns the per-check detail and the overall verdict.
pub fn verdict(levels: &[Level], band: &PathBand, g: &Global) -> (Vec<Check>, bool) {
    let r = g.refinement_ratio;
    let mut checks = Vec::new();
    for (region, accs) in [
        ("full", Some(levels.iter().map(|l| l.full.clone()).collect::<Vec<_>>())),
        (
            "interior",
            levels.iter().map(|l| l.interior.clone()).collect::<Option<Vec<_>>>(),
        ),
    ] {
        let Some(accs) = accs else { continue };
        for (vi, var) in VARS.iter().enumerate() {
            for (ni, norm) in NORMS.iter().enumerate() {
                let Some(b) = band.band(region, ni) else { continue };
                let errs: Vec<f64> = accs.iter().map(|a| a.norms()[vi][ni]).collect();
                let hs: Vec<f64> = levels.iter().map(|l| l.h).collect();
                let orders = observed_orders(&errs, r);
                let finest = *orders.last().unwrap_or(&f64::NAN);
                let prev = if orders.len() >= 2 { orders[orders.len() - 2] } else { f64::NAN };
                let asym_delta = (finest - prev).abs();
                let monotone = errs.windows(2).all(|w| w[1] < w[0]);
                let in_band = finest >= b[0] && finest <= b[1];
                let asym_ok = asym_delta <= band.asym_tol;
                let scale = accs.last().map(|a| a.scales()[vi]).unwrap_or(1.0);
                let above_floor =
                    errs.last().copied().unwrap_or(0.0) > g.error_floor_rel * scale.max(1.0);
                checks.push(Check {
                    region,
                    var,
                    norm,
                    finest_order: finest,
                    prev_order: prev,
                    fitted: fitted_order(&hs, &errs),
                    band: b,
                    asym_delta,
                    asym_tol: band.asym_tol,
                    monotone,
                    above_floor,
                    pass: monotone && in_band && asym_ok && above_floor,
                });
            }
        }
    }
    let all = !checks.is_empty() && checks.iter().all(|c| c.pass);
    (checks, all)
}

// ─── Output ──────────────────────────────────────────────────────────────────

/// Append this path's per-level, per-region, per-variable, per-norm errors to a
/// CSV, so `sweep.py` can recompute every order independently of the Rust gate.
pub fn write_csv(out: &str, path_id: &str, ranks: usize, levels: &[Level]) {
    use std::io::Write;
    let mut f = std::fs::File::create(out)
        .unwrap_or_else(|e| panic!("cannot write {out}: {e}"));
    writeln!(
        f,
        "path,ranks,n,h,n_cells,steps,t_final,residual_ratio,region,var,norm,err,scale"
    )
    .unwrap();
    for l in levels {
        for (region, acc) in
            [("full", Some(&l.full)), ("interior", l.interior.as_ref())]
        {
            let Some(acc) = acc else { continue };
            let norms = acc.norms();
            let scales = acc.scales();
            for (vi, var) in VARS.iter().enumerate() {
                for (ni, norm) in NORMS.iter().enumerate() {
                    writeln!(
                        f,
                        "{path_id},{ranks},{},{:.17e},{},{},{:.17e},{:.6e},{region},{var},{norm},{:.17e},{:.17e}",
                        l.n, l.h, l.n_cells, l.steps, l.t_final, l.residual_ratio,
                        norms[vi][ni], scales[vi]
                    )
                    .unwrap();
                }
            }
        }
    }
}

/// Human-readable table: the density ladder in full, then the per-check verdict.
pub fn print_report(path_id: &str, band: &PathBand, levels: &[Level], checks: &[Check], ok: bool) {
    println!("\n──────────────────────────────────────────────────────────────────────");
    println!("MMS order of accuracy — path '{path_id}'");
    println!("  {}", band.title);
    println!("  formal order = {:.1}   asymptotic tolerance = {:.2}", band.formal_order, band.asym_tol);
    println!("──────────────────────────────────────────────────────────────────────");
    println!(
        "{:>6} {:>12} {:>9} {:>8} {:>12} {:>12} {:>12}",
        "N", "h", "cells", "steps", "L1(rho)", "L2(rho)", "Linf(rho)"
    );
    for l in levels {
        let nr = l.full.norms();
        println!(
            "{:>6} {:>12.5e} {:>9} {:>8} {:>12.5e} {:>12.5e} {:>12.5e}",
            l.n, l.h, l.n_cells, l.steps, nr[0][0], nr[0][1], nr[0][2]
        );
    }
    println!("\n{:>9} {:>6} {:>5} {:>8} {:>8} {:>8} {:>14} {:>7} {:>5}",
        "region", "var", "norm", "p_fine", "p_prev", "fit", "band", "|Δp|", "");
    for c in checks {
        println!(
            "{:>9} {:>6} {:>5} {:>8.3} {:>8.3} {:>8.3} {:>14} {:>7.3} {:>5}",
            c.region, c.var, c.norm, c.finest_order, c.prev_order, c.fitted,
            format!("[{:.2},{:.2}]", c.band[0], c.band[1]),
            c.asym_delta,
            if c.pass { "PASS" } else { "FAIL" },
        );
    }
    let bad: Vec<&Check> = checks.iter().filter(|c| !c.pass).collect();
    if !bad.is_empty() {
        println!("\nfailing checks:");
        for c in bad {
            println!(
                "  {region}/{var}/{norm}: p_finest={p:.3} band=[{lo:.2},{hi:.2}] |Δp|={d:.3} (tol {t:.2}) monotone={m} above_roundoff_floor={f}",
                region = c.region, var = c.var, norm = c.norm, p = c.finest_order,
                lo = c.band[0], hi = c.band[1], d = c.asym_delta, t = c.asym_tol,
                m = c.monotone, f = c.above_floor,
            );
        }
    }
    println!("\nPATH '{path_id}': {}", if ok { "PASS" } else { "FAIL" });
}
