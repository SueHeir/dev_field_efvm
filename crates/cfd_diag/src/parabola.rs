//! Even-parabola fit of a front shape, and the protrusion metric built on it.
//!
//! Harvested from `examples/bench_carbuncle/cylinder_carbuncle.rs`.

use crate::Front;

/// `x = a + b y²` — the leading shape of a bow shock near its nose, and an even
/// function of `y` by construction, so a fit over one side constrains the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvenParabola {
    pub a: f64,
    pub b: f64,
}

impl EvenParabola {
    /// Evaluate the fit at `y`.
    pub fn at(&self, y: f64) -> f64 {
        self.a + self.b * y * y
    }

    /// Radius of curvature at the nose, `R_c = 1 / (2 b)`. `inf` for `b = 0`.
    pub fn nose_radius(&self) -> f64 {
        1.0 / (2.0 * self.b)
    }
}

/// Least-squares fit of `x = a + b y²` to `(y, x)` samples.
///
/// Degenerate input (fewer than two distinct `y²`) returns the mean `x` with
/// `b = 0`, i.e. a flat front, which is the least committal answer available.
pub fn fit_even_parabola(pts: &[(f64, f64)]) -> EvenParabola {
    let n = pts.len() as f64;
    let (mut s1, mut s2, mut sx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for &(y, x) in pts {
        let w = y * y;
        s1 += w; // Σ y²
        s2 += w * w; // Σ y⁴
        sx += x; // Σ x
        sxy += w * x; // Σ y² x
    }
    let det = n * s2 - s1 * s1;
    if det.abs() < 1e-300 {
        return EvenParabola { a: sx / n, b: 0.0 };
    }
    EvenParabola { a: (sx * s2 - s1 * sxy) / det, b: (n * sxy - s1 * sx) / det }
}

/// Result of the off-nose-fit / on-nose-evaluate protrusion measurement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Protrusion {
    /// `max (fit(y) − x_s(y)) / Δx` over the nose band, in cells. Positive when
    /// the measured front bulges **upstream** of the smooth shape extrapolated
    /// from off-nose rows, which is what a carbuncle does.
    ///
    /// `+inf` when the nose band found no front at all: a bow-shock diagnostic
    /// with no bow shock under the nose is a failure, not a vacuous pass.
    pub cells: f64,
    /// `y` of the worst row. `NaN` when the nose band is empty.
    pub at_y: f64,
    /// The fit itself, so a caller can plot it or check its nose radius against
    /// a correlation.
    pub fit: EvenParabola,
    /// Rows that went into the fit.
    pub n_fit: usize,
    /// Rows evaluated in the nose band.
    pub n_nose: usize,
}

/// Fit the front **off** the nose and evaluate the residual **on** it.
///
/// The band split is the whole trick, and it is worth spelling out: a carbuncle
/// sits on the stagnation line, so any fit that includes the nose rows absorbs
/// the carbuncle into its own `a` and reports a small residual. Fitting only
/// `nose_frac ≤ |y|/radius ≤ fit_hi_frac` and *extrapolating* into
/// `|y|/radius < nose_frac` gives the fit no chance to hide the defect it is
/// being used to find.
///
/// `bench_carbuncle` uses `nose_frac = 0.3`, `fit_hi_frac = 1.0` on a cylinder
/// of radius `R`, with a pass band of `1.0` cell.
///
/// Rows with no front are skipped on both sides of the split.
pub fn nose_protrusion(
    front: &Front,
    y0: f64,
    radius: f64,
    dx: f64,
    nose_frac: f64,
    fit_hi_frac: f64,
) -> Protrusion {
    let mut fit_pts: Vec<(f64, f64)> = Vec::new();
    let mut nose_pts: Vec<(f64, f64)> = Vec::new();
    for (j, &y_abs) in front.y.iter().enumerate() {
        let Some(xs) = front.x[j] else { continue };
        let y = y_abs - y0;
        let r = y.abs() / radius;
        if (nose_frac..=fit_hi_frac).contains(&r) {
            fit_pts.push((y, xs));
        } else if r < nose_frac {
            nose_pts.push((y, xs));
        }
    }
    let fit = fit_even_parabola(&fit_pts);
    let mut cells = f64::NEG_INFINITY;
    let mut at_y = f64::NAN;
    for &(y, xs) in &nose_pts {
        let p = (fit.at(y) - xs) / dx;
        if p > cells {
            cells = p;
            at_y = y;
        }
    }
    if nose_pts.is_empty() {
        cells = f64::INFINITY;
        at_y = f64::NAN;
    }
    Protrusion { cells, at_y, fit, n_fit: fit_pts.len(), n_nose: nose_pts.len() }
}
