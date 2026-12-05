//! The locator's own error bar.
//!
//! A sub-cell locator is a measuring instrument, and the diagnostics built on it
//! — front roughness, front asymmetry, nose protrusion — are differences of its
//! readings. A difference of noisy readings is noisier than the readings: a
//! second difference across three rows amplifies a per-row position error by up
//! to a factor of four. So a roughness tolerance set by eye is a tolerance set
//! against an unknown noise floor, and the margin it reports is not a margin.
//!
//! That is not hypothetical. `bench_billig_standoff` gates front roughness at
//! `0.5` cells and measured `0.465` on case `m6_r20_hllc_fo` — a 7 % margin on a
//! diagnostic whose whole purpose is to sit an *order of magnitude* above
//! locator noise. The number this module produces is what that band should have
//! been derived from.
//!
//! # Method
//!
//! Lay an **analytic** front on the same grid the benchmark uses, run the real
//! locator on it, and compare against the position you put it at. Because the
//! front is analytic it is exactly smooth and exactly symmetric, so every cell
//! of roughness and every cell of asymmetry the locator reports is the
//! instrument, not the flow.
//!
//! Two probes, at two levels:
//!
//! * [`measure_subcell_noise`] — one row, translated across one cell in equal
//!   sub-cell steps. This is the **quantisation** of the locator itself: how its
//!   reported position errs as a function of where the front happens to sit
//!   relative to the cell centres. `GradientMax`'s parabolic refinement has a
//!   systematic, periodic bias here; `HalfJumpCrossing`, which reports cell
//!   centres, has an error of exactly the sub-cell phase.
//!
//! * [`measure_front_noise`] — the whole row grid, with a curved front, run
//!   through the same windowing the benchmark uses. This is the floor of the
//!   *transverse* diagnostics, and it is the one a roughness band should be
//!   derived from, because it carries the row-to-row phase correlation that a
//!   single-row measurement cannot see.
//!
//! Both report in **cells**. The probes use `Δx = 1`, which costs nothing: both
//! rules' errors scale linearly with `Δx`, so the error in cells is
//! `Δx`-independent — which is exactly why cells, and not lengths, are the unit
//! a resolution-independent band can be written in.

use crate::{locate_front, FrontRule, Front, Row, SearchWindow};

/// Shape of the analytic front used to probe the locator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ProbeShape {
    /// An exact discontinuity: `lo` for `x < x₀`, `hi` for `x ≥ x₀`. The limiting
    /// case — infinitely well resolved, and the one case where a captured shock
    /// never actually looks like this.
    Step,
    /// A linear ramp of total width `width_cells`, centred on `x₀`.
    ///
    /// A *first-order* scheme's captured shock, near enough. Note that a ramp
    /// has a **constant** gradient across its interior, so
    /// [`FrontRule::GradientMax`]'s argmax is degenerate on it: the discrete
    /// argmax is the *first* cell of a plateau `width_cells − 2` wide. Up to
    /// about four cells the `±½`-cell clamp on the parabolic shift happens to
    /// recentre it exactly; beyond that the reported position is biased
    /// upstream by `(width_cells − 4)/2` cells. This shape is in here to
    /// measure that, not to flatter the locator.
    Ramp { width_cells: f64 },
    /// `lo + (hi − lo) · ½ (1 + tanh((x − x₀)/width_cells))`.
    ///
    /// A smooth, strictly monotone front with a genuine single gradient maximum
    /// at `x₀`. The closest analytic stand-in for a captured shock from a
    /// second-order scheme, and the shape the `GradientMax` refinement was
    /// designed for.
    Tanh { width_cells: f64 },
}

/// The analytic front: a shape plus the two states it separates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProbeProfile {
    pub shape: ProbeShape,
    /// Upstream state (low `x`).
    pub lo: f64,
    /// Downstream state (high `x`).
    pub hi: f64,
}

impl ProbeProfile {
    /// A unit jump (`lo = 1`, `hi = 2`) of the given shape — enough for a
    /// position measurement, which is scale-free in the field.
    pub fn unit(shape: ProbeShape) -> Self {
        Self { shape, lo: 1.0, hi: 2.0 }
    }

    /// The half-jump level, i.e. the `trigger` a
    /// [`FrontRule::HalfJumpCrossing`] must be given to find *this* front.
    pub fn half_jump_level(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    /// Sample the profile at `x`, for a front at `x0`, with cell size `dx`.
    pub fn at(&self, x: f64, x0: f64, dx: f64) -> f64 {
        let t = (x - x0) / dx; // position relative to the front, in cells
        let s = match self.shape {
            ProbeShape::Step => {
                if t < 0.0 {
                    0.0
                } else {
                    1.0
                }
            }
            ProbeShape::Ramp { width_cells } => {
                let w = width_cells.max(f64::MIN_POSITIVE);
                (t / w + 0.5).clamp(0.0, 1.0)
            }
            ProbeShape::Tanh { width_cells } => {
                let w = width_cells.max(f64::MIN_POSITIVE);
                0.5 * (1.0 + (t / w).tanh())
            }
        };
        self.lo + (self.hi - self.lo) * s
    }

    /// Fill `f` from `xs` for a front at `x0`.
    pub fn sample(&self, xs: &[f64], x0: f64, dx: f64, f: &mut Vec<f64>) {
        f.clear();
        f.extend(xs.iter().map(|&x| self.at(x, x0, dx)));
    }
}

/// The locator's sub-cell quantisation, measured over one cell of front travel.
///
/// All four numbers are in **cells**, and all four are errors against the exact
/// front position, so a locator with a constant offset shows it in
/// `mean_bias_cells` while a locator that merely jitters shows it in
/// `ptp_cells`. A band derived from this should use `max_abs_cells`, because the
/// front in a real case sits at whatever sub-cell phase it sits at and the
/// benchmark gets one draw.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SubcellNoise {
    /// Sub-cell phases sampled.
    pub phases: usize,
    /// Phases at which the locator reported no front at all.
    pub no_front: usize,
    /// `max |reported − exact|`.
    pub max_abs_cells: f64,
    /// Root mean square of `reported − exact`.
    pub rms_cells: f64,
    /// Peak-to-peak of `reported − exact`: the quantisation amplitude.
    pub ptp_cells: f64,
    /// Mean of `reported − exact`: the systematic part.
    pub mean_bias_cells: f64,
}

/// Translate an analytic front across one cell and measure the locator's error.
///
/// `n` is the row length in cells (64 is plenty; the front sits at the middle).
/// `phases` sub-cell offsets are sampled uniformly over `[0, 1)` cell.
///
/// Phases where the locator reports no front are counted in
/// [`SubcellNoise::no_front`] and excluded from the statistics — so a rule whose
/// `g_min` is too high shows up as a count, not as a quietly better error.
pub fn measure_subcell_noise(
    rule: &FrontRule,
    profile: &ProbeProfile,
    n: usize,
    phases: usize,
) -> SubcellNoise {
    let dx = 1.0;
    let xs: Vec<f64> = (0..n).map(|i| i as f64 * dx).collect();
    let mut f: Vec<f64> = Vec::with_capacity(n);
    let mut errs: Vec<f64> = Vec::with_capacity(phases);
    let mut no_front = 0usize;
    let base = (n / 2) as f64 * dx;
    for k in 0..phases.max(1) {
        let x0 = base + (k as f64 / phases.max(1) as f64) * dx;
        profile.sample(&xs, x0, dx, &mut f);
        match locate_front(Row::new(&xs, &f, dx), &SearchWindow::unbounded(), rule) {
            Some(hit) => errs.push((hit.x - x0) / dx),
            None => no_front += 1,
        }
    }
    let m = errs.len() as f64;
    if errs.is_empty() {
        return SubcellNoise {
            phases: phases.max(1),
            no_front,
            max_abs_cells: f64::NAN,
            rms_cells: f64::NAN,
            ptp_cells: f64::NAN,
            mean_bias_cells: f64::NAN,
        };
    }
    let mean = errs.iter().sum::<f64>() / m;
    let rms = (errs.iter().map(|e| e * e).sum::<f64>() / m).sqrt();
    let max_abs = errs.iter().fold(0.0f64, |a, e| a.max(e.abs()));
    let (lo, hi) = errs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &e| (l.min(e), h.max(e)));
    SubcellNoise {
        phases: phases.max(1),
        no_front,
        max_abs_cells: max_abs,
        rms_cells: rms,
        ptp_cells: hi - lo,
        mean_bias_cells: mean,
    }
}

/// The grid and the analytic front geometry [`measure_front_noise`] probes on.
///
/// Set it from the case you are about to gate, not from a round number: the
/// floor depends on the resolution, on how curved the front is relative to the
/// row spacing, and on where the search window cuts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FrontProbeGeometry {
    /// Cells along `x`.
    pub nx: usize,
    /// Rows along `y`.
    pub ny: usize,
    /// Cell size. Rows are spaced `dx` apart too, as on a uniform mesh.
    pub dx: f64,
    /// Low `x` edge of the domain.
    pub x_lo: f64,
    /// Rows span `[−y_half, y_half]`, cell-centred.
    pub y_half: f64,
    /// Nose `x` of the analytic front (negative, upstream of a body at the
    /// origin).
    pub x_nose: f64,
    /// Nose radius of curvature of the analytic front:
    /// `x_s(y) = x_nose + y² / (2 rc)`.
    pub rc: f64,
    /// Body radius, for [`SearchWindow::billig_blunt_body`] and for the
    /// roughness band.
    pub radius: f64,
    /// Roughness band, in body radii. Billig uses `1.0`.
    pub roughness_band_radii: f64,
}

impl FrontProbeGeometry {
    /// `bench_billig_standoff`'s grid at `cells_per_radius` cells per body
    /// radius, with the analytic front placed at a standoff of
    /// `delta_over_r · radius` and the Billig shock-curvature radius
    /// `rc_over_r · radius`.
    ///
    /// This is the constructor that makes the measurement comparable with the
    /// benchmark's own `rough_cells`: same `Δx`, same row count, same window.
    pub fn billig(
        cells_per_radius: usize,
        delta_over_r: f64,
        rc_over_r: f64,
        x_lo_over_r: f64,
        y_half_over_r: f64,
    ) -> Self {
        let radius = 1.0;
        let dx = radius / cells_per_radius as f64;
        Self {
            nx: ((0.0 - x_lo_over_r) * radius / dx).round() as usize,
            ny: (2.0 * y_half_over_r * radius / dx).round() as usize,
            dx,
            x_lo: x_lo_over_r * radius,
            y_half: y_half_over_r * radius,
            x_nose: -(radius + delta_over_r * radius),
            rc: rc_over_r * radius,
            radius,
            roughness_band_radii: 1.0,
        }
    }

    /// Exact front position on the row at `y`.
    pub fn exact_x(&self, y: f64) -> f64 {
        self.x_nose + y * y / (2.0 * self.rc)
    }

    /// Cell-centre `y` of row `j`.
    pub fn row_y(&self, j: usize) -> f64 {
        -self.y_half + (j as f64 + 0.5) * self.dx
    }
}

/// What the transverse diagnostics read on a front that has, by construction,
/// nothing wrong with it.
///
/// Every field is in **cells**. `roughness_cells` and `asymmetry_cells` are the
/// numbers a benchmark's own `rough_cells` / `asym_cells` would print on this
/// front — i.e. their noise floor. `roughness_cells_exact` is how much of the
/// roughness is the front's real curvature rather than the locator, so the two
/// together say whether a measured roughness is instrument or flow.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FrontNoiseBudget {
    /// `max |x_located − x_exact| / Δx` over rows inside the band.
    pub position_cells: f64,
    /// RMS of the same.
    pub position_rms_cells: f64,
    /// `Front::roughness_cells` of the **located** front.
    pub roughness_cells: f64,
    /// `Front::roughness_cells` of the **exact** front sampled on the same rows:
    /// the irreducible part, `= Δx / rc` for a parabolic front (verified in the
    /// crate's tests). Subtract it from `roughness_cells` with
    /// [`FrontNoiseBudget::roughness_excess_cells`] to get the locator's own
    /// contribution.
    pub roughness_cells_exact: f64,
    /// `Front::asymmetry_cells` of the located front. Exactly symmetric input,
    /// so this is pure instrument.
    pub asymmetry_cells: f64,
    /// Rows that found a front, and rows scanned.
    pub rows_found: usize,
    pub rows_total: usize,
}

impl FrontNoiseBudget {
    /// The locator's own contribution to the roughness reading, in cells:
    /// `roughness_cells − roughness_cells_exact`.
    ///
    /// This is the quantity a roughness band must clear, and the one that
    /// [`budget_from_position_noise`]'s `4 e` bounds. It is also the one that
    /// does **not** improve under refinement: the geometric part falls like
    /// `Δx / rc`, but a sub-cell position error is a fixed fraction of a cell at
    /// every resolution, so a roughness band written in cells has a floor that
    /// a finer grid does not buy you out of. Measured, not asserted — see the
    /// crate README.
    pub fn roughness_excess_cells(&self) -> f64 {
        self.roughness_cells - self.roughness_cells_exact
    }
}

/// Measure the transverse diagnostics' noise floor on an analytic curved front.
///
/// Runs the real [`locate_front`] on every row of `geom`'s grid, through
/// [`SearchWindow::billig_blunt_body`], against a front the caller placed
/// exactly. For [`FrontRule::HalfJumpCrossing`] pass
/// `trigger = profile.half_jump_level()`, or the measurement is of a different
/// front than the one laid down.
pub fn measure_front_noise(
    rule: &FrontRule,
    profile: &ProbeProfile,
    geom: &FrontProbeGeometry,
) -> FrontNoiseBudget {
    let dx = geom.dx;
    let xs: Vec<f64> = (0..geom.nx).map(|i| geom.x_lo + (i as f64 + 0.5) * dx).collect();
    let mut f: Vec<f64> = Vec::with_capacity(geom.nx);
    let mut located = Front::default();
    let mut exact = Front::default();
    let band = geom.roughness_band_radii * geom.radius;
    let mut errs: Vec<f64> = Vec::new();
    for j in 0..geom.ny {
        let y = geom.row_y(j);
        let x_exact = geom.exact_x(y);
        profile.sample(&xs, x_exact, dx, &mut f);
        let win = SearchWindow::billig_blunt_body(y, geom.radius, dx);
        let hit = locate_front(Row::new(&xs, &f, dx), &win, rule);
        located.y.push(y);
        located.x.push(hit.map(|h| h.x));
        exact.y.push(y);
        exact.x.push(Some(x_exact));
        if let Some(h) = hit {
            if y.abs() <= band {
                errs.push((h.x - x_exact) / dx);
            }
        }
    }
    let m = errs.len().max(1) as f64;
    FrontNoiseBudget {
        position_cells: errs.iter().fold(0.0f64, |a, e| a.max(e.abs())),
        position_rms_cells: (errs.iter().map(|e| e * e).sum::<f64>() / m).sqrt(),
        roughness_cells: located.roughness_cells(dx, 0.0, band),
        roughness_cells_exact: exact.roughness_cells(dx, 0.0, band),
        asymmetry_cells: located.asymmetry_cells(dx, 0.0),
        rows_found: located.found(),
        rows_total: located.len(),
    }
}

/// Propagate a per-row position noise `e` (in cells) into the transverse
/// diagnostics, **analytically**.
///
/// Asymmetry is a first difference of two rows, so its worst case is `2 e`;
/// roughness is a second difference of three, so `4 e`. Both bound the
/// locator's **excess** over the front's own geometry — compare against
/// [`FrontNoiseBudget::roughness_excess_cells`], not against
/// `roughness_cells`, which also contains the real `Δx / rc` of a curved
/// front.
///
/// It is a bound, and a loose one: adjacent rows of a smooth front sit at
/// nearly the same sub-cell phase, so their errors are strongly correlated and
/// largely cancel in the difference. On an exactly mirror-symmetric row grid the
/// cancellation in the *asymmetry* is total — `measure_front_noise` reports
/// exactly `0.0` there, against this function's `2 e`. Use it as a sanity check
/// on [`measure_front_noise`], never instead of it: the measurement knows about
/// the correlation and this does not.
pub fn budget_from_position_noise(e: f64) -> FrontNoiseBudget {
    FrontNoiseBudget {
        position_cells: e,
        position_rms_cells: e,
        roughness_cells: 4.0 * e,
        roughness_cells_exact: 0.0,
        asymmetry_cells: 2.0 * e,
        rows_found: 0,
        rows_total: 0,
    }
}

/// A tolerance `factor` times a measured noise floor, with a floor of
/// `factor × f64::MIN_POSITIVE` so a zero measurement cannot produce a band of
/// zero.
///
/// `factor = 10.0` is the "order of magnitude above locator noise" a shape
/// diagnostic should be gated at. If the tolerance this returns is larger than
/// the number you were hoping to gate at, the honest move is to report the
/// diagnostic rather than gate it, or to refine the grid — not to keep the
/// tighter band and call the 7 % margin a margin.
pub fn tolerance_above_noise(noise_cells: f64, factor: f64) -> f64 {
    (factor * noise_cells).max(factor * f64::MIN_POSITIVE)
}
