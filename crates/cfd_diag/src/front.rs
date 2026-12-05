//! The 2-D row-wise front locator: one position per transverse row, giving
//! `x_s(y)` for a bow shock, an oblique shock, a Mach disk or a slip line.
//!
//! # Why two rules and not one
//!
//! `bench_billig_standoff` and `bench_carbuncle` both wrote a front locator, and
//! they are not the same locator because they are not measuring the same thing:
//!
//! * Billig measures a **standoff distance** and compares it with a correlation
//!   to a few per cent. It needs the position to be better than a cell, so it
//!   takes the maximum of `|∂ρ/∂x|` and refines it with the vertex of a parabola
//!   through the three gradient samples around the discrete argmax. That buys
//!   sub-cell resolution; it costs robustness, because a gradient maximum exists
//!   on *any* field and a floor (`g_min`) is the only thing standing between the
//!   locator and a confident report of a shock that is not there.
//!
//! * Carbuncle measures the **shape** of the front relative to itself. It does
//!   not need sub-cell accuracy — it needs a rule so blunt that a carbuncle
//!   cannot hide in it. So it takes the first cell, scanning from the inflow,
//!   whose pressure reaches the half-jump level between the freestream and the
//!   normal-shock state. That is monotone in the captured profile and immune to
//!   the gradient wiggle a carbuncle produces, and it deliberately reports a
//!   *cell centre*: adding a parabolic refinement to it would add exactly the
//!   kind of structure the protrusion metric is trying to detect.
//!
//! Collapsing those into one rule would quietly break one of the two gates, so
//! the rule is [selectable](FrontRule) and the trade-off is documented here
//! instead of being rediscovered. Use `GradientMax` for a *distance*,
//! `HalfJumpCrossing` for a *shape*.

/// One row of a cell-centred field, with the geometry the locator needs.
#[derive(Clone, Copy, Debug)]
pub struct Row<'a> {
    /// Cell-centre coordinates along the row. Uniform, increasing.
    pub xs: &'a [f64],
    /// The field to find the front in — density for `GradientMax`, pressure for
    /// `HalfJumpCrossing`, as the two source benchmarks use them.
    pub f: &'a [f64],
    /// Cell size. Passed rather than derived so a caller with a graded mesh gets
    /// a loud wrong answer instead of a quiet one.
    pub dx: f64,
    /// Optional solid mask, as `cfd_state::SolidMask` provides for an immersed
    /// body. `HalfJumpCrossing` reports **no front** for a row whose scan
    /// reaches a solid cell before the trigger level — the shock never got
    /// there. `GradientMax` skips solid cells as non-finite.
    pub solid: Option<&'a [bool]>,
}

impl<'a> Row<'a> {
    /// A row with no solid mask.
    pub fn new(xs: &'a [f64], f: &'a [f64], dx: f64) -> Self {
        Self { xs, f, dx, solid: None }
    }

    /// The same row, with a solid mask.
    pub fn with_solid(mut self, solid: &'a [bool]) -> Self {
        self.solid = Some(solid);
        self
    }

    fn blocked(&self, i: usize) -> bool {
        self.solid.is_some_and(|s| s.get(i).copied().unwrap_or(false))
    }
}

/// How to decide where the front is on a row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FrontRule {
    /// Maximum of `|∂f/∂x|`, refined to sub-cell precision.
    ///
    /// Gradients are central differences `g_i = |f[i+1] − f[i−1]| / (2 Δx)`.
    /// The discrete argmax `i*` is refined by the vertex of the parabola through
    /// `(g_{i*−1}, g_{i*}, g_{i*+1})`, clamped to `±½` cell — a vertex outside
    /// that is not a peak at `i*` and is rejected as noise rather than
    /// extrapolated.
    ///
    /// `g_min` is the floor below which the row reports **no front**. It is the
    /// only defence against this rule's failure mode, which is to report the
    /// largest wiggle on a smooth field with total conviction. Set it from the
    /// physics (a fraction of the expected `Δρ / Δx` across the captured shock),
    /// never from what makes a case pass.
    GradientMax {
        /// Floor on the peak `|∂f/∂x|`, in field units per unit length.
        g_min: f64,
    },
    /// First sample, scanning from the low-`x` end of the window, with
    /// `f ≥ trigger`.
    ///
    /// **Direction.** The scan runs from the window's **low-`x`** end, so this
    /// finds the first crossing of a front whose high-`f` side is at high `x` —
    /// a bow shock standing ahead of a body in a flow along `+x`, which is the
    /// case it was harvested from. A shock running the *other* way (the
    /// post-shock state at low `x`, as in a Quirk duct) needs the mirror of
    /// this rule: the **last** sample above `trigger`. That variant is not here
    /// yet; see `docs/migrations/README.md`. Passing this rule such a front will
    /// return the first cell of the post-shock region, which is not the front
    /// and is not an error either — check which way your shock is going.
    ///
    /// `trigger` is the half-jump level: `f_lo + ½ (f_hi − f_lo)` for the two
    /// states the front separates (in `bench_carbuncle`,
    /// `p∞ + ½ (p₂ − p∞)` with `p₂` the Rankine–Hugoniot static pressure behind
    /// a normal shock at `M∞`). The reported position is the **cell centre**:
    /// this rule is deliberately not sub-cell refined, see the module docs.
    HalfJumpCrossing {
        /// Field value that marks the front.
        trigger: f64,
    },
}

/// Where the front is on one row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FrontHit {
    /// Reported position, sub-cell refined where the rule does that.
    pub x: f64,
    /// Cell index of the discrete detection.
    pub index: usize,
    /// Centre of that cell: the unrefined answer.
    pub x_cell: f64,
    /// `(x − x_cell) / dx`, in cells. Exactly `0.0` for
    /// [`FrontRule::HalfJumpCrossing`]; in `[−0.5, 0.5]` for
    /// [`FrontRule::GradientMax`]. This is the quantity whose statistics
    /// [`crate::measure_subcell_noise`] measures.
    pub subcell_shift: f64,
    /// Peak `|∂f/∂x|` for `GradientMax`; the field value at the crossing cell
    /// for `HalfJumpCrossing`. Reported so a caller can see *how much* front it
    /// found, not only where.
    pub strength: f64,
}

/// Where on the row the front is allowed to be.
///
/// Both the lower and the upper bound are inclusive and in the units of `xs`.
/// Default is the whole row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SearchWindow {
    pub x_min: f64,
    pub x_max: f64,
}

impl Default for SearchWindow {
    fn default() -> Self {
        Self { x_min: f64::NEG_INFINITY, x_max: f64::INFINITY }
    }
}

impl SearchWindow {
    /// The whole row.
    pub fn unbounded() -> Self {
        Self::default()
    }

    /// Explicit bounds.
    pub fn new(x_min: f64, x_max: f64) -> Self {
        Self { x_min, x_max }
    }

    /// The exclusion window `bench_billig_standoff` uses on a blunt body at the
    /// origin with its nose toward `−x`: everything upstream of the body
    /// surface, and nothing downstream of the shoulder.
    ///
    /// Two separate exclusions, for two separate failure modes:
    ///
    /// * **Body shadow.** Inside the body's transverse extent (`|y| < radius`)
    ///   the search stops `standoff_cells · Δx` upstream of the surface at
    ///   `x_body = −√(radius² − y²)`. Without that, the ghost-cell IBM's own
    ///   density step at the immersed surface is a larger `|∂ρ/∂x|` than the bow
    ///   shock and the locator reports the body instead of the shock. Outside
    ///   the shadow `x_body` is taken as `0` (the body's widest station).
    ///
    /// * **Shoulder.** The window never extends past `−shoulder_frac · radius`,
    ///   so the shoulder expansion — a real, strong, *downstream* gradient —
    ///   cannot be mistaken for the bow shock on a row that the shock has not
    ///   reached.
    ///
    /// Billig's values are `standoff_cells = 1.5`, `shoulder_frac = 0.25`; see
    /// [`SearchWindow::billig_blunt_body`].
    pub fn upstream_of_blunt_body(
        y: f64,
        radius: f64,
        dx: f64,
        standoff_cells: f64,
        shoulder_frac: f64,
    ) -> Self {
        let x_body = if y.abs() < radius { -(radius * radius - y * y).sqrt() } else { 0.0 };
        Self {
            x_min: f64::NEG_INFINITY,
            x_max: (x_body - standoff_cells * dx).min(-shoulder_frac * radius),
        }
    }

    /// [`SearchWindow::upstream_of_blunt_body`] with the constants
    /// `bench_billig_standoff` declared: `1.5` cells of clearance from the
    /// surface, shoulder cut at `0.25 R`.
    pub fn billig_blunt_body(y: f64, radius: f64, dx: f64) -> Self {
        Self::upstream_of_blunt_body(y, radius, dx, 1.5, 0.25)
    }
}

/// Locate the front on one row, or report that there is none.
///
/// Returns `None` when the row is too short, when no sample lies in the window,
/// or when the rule's own criterion is not met (`GradientMax`: the peak gradient
/// is below `g_min`, or is `NaN`; `HalfJumpCrossing`: the scan reached the end of
/// the window, or a solid cell, without the field reaching `trigger`).
pub fn locate_front(row: Row<'_>, win: &SearchWindow, rule: &FrontRule) -> Option<FrontHit> {
    let n = row.xs.len();
    if row.f.len() != n {
        return None;
    }
    match *rule {
        FrontRule::GradientMax { g_min } => locate_gradient_max(row, win, g_min),
        FrontRule::HalfJumpCrossing { trigger } => locate_half_jump(row, win, trigger),
    }
}

fn locate_gradient_max(row: Row<'_>, win: &SearchWindow, g_min: f64) -> Option<FrontHit> {
    let (xs, f, dx) = (row.xs, row.f, row.dx);
    let n = xs.len();
    if n < 5 {
        return None;
    }
    let finite = |i: usize| f[i].is_finite() && !row.blocked(i);
    let grad = |i: usize| (f[i + 1] - f[i - 1]).abs() / (2.0 * dx);
    let mut best: Option<(usize, f64)> = None;
    for (i, &x) in xs.iter().enumerate().take(n - 1).skip(1) {
        if x > win.x_max {
            break;
        }
        if x < win.x_min {
            continue;
        }
        if !(finite(i - 1) && finite(i) && finite(i + 1)) {
            continue;
        }
        let g = grad(i);
        if best.is_none_or(|(_, gb)| g > gb) {
            best = Some((i, g));
        }
    }
    let (i, g) = best?;
    // Written as a negated comparison deliberately: a NaN peak must fail the
    // floor and return "no shock", which `g < g_min` would not do. clippy's
    // neg_cmp_op_on_partial_ord is exactly wrong here — the incomparable case is
    // the one this is for.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    if !(g >= g_min) {
        return None;
    }
    let x_cell = xs[i];
    if i < 2 || i + 2 >= n {
        return Some(FrontHit { x: x_cell, index: i, x_cell, subcell_shift: 0.0, strength: g });
    }
    let (gm, gp) = (grad(i - 1), grad(i + 1));
    let den = gm - 2.0 * g + gp;
    let shift = if den < 0.0 { (0.5 * (gm - gp) / den).clamp(-0.5, 0.5) } else { 0.0 };
    Some(FrontHit {
        x: x_cell + shift * dx,
        index: i,
        x_cell,
        subcell_shift: shift,
        strength: g,
    })
}

fn locate_half_jump(row: Row<'_>, win: &SearchWindow, trigger: f64) -> Option<FrontHit> {
    let (xs, f) = (row.xs, row.f);
    for i in 0..xs.len() {
        if xs[i] < win.x_min {
            continue;
        }
        if xs[i] > win.x_max {
            return None;
        }
        if row.blocked(i) {
            return None;
        }
        if f[i] >= trigger {
            return Some(FrontHit {
                x: xs[i],
                index: i,
                x_cell: xs[i],
                subcell_shift: 0.0,
                strength: f[i],
            });
        }
    }
    None
}

/// A detected front: one `x_s` per transverse row, `None` where that row had no
/// front.
///
/// `y` and `x` are the same length. Holes are kept rather than dropped so a
/// caller can see *which* rows failed — a front that stops halfway up the
/// domain is a result, not a shorter list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Front {
    /// Transverse coordinate of each row.
    pub y: Vec<f64>,
    /// Front position on each row.
    pub x: Vec<Option<f64>>,
}

/// Locate the front on every row of a field supplied row by row.
///
/// `rows` yields `(y, Row, SearchWindow)` so the window can depend on `y` — which
/// it must for a blunt body, see [`SearchWindow::upstream_of_blunt_body`].
pub fn scan_front<'a, I>(rows: I, rule: &FrontRule) -> Front
where
    I: IntoIterator<Item = (f64, Row<'a>, SearchWindow)>,
{
    let mut front = Front::default();
    for (y, row, win) in rows {
        front.y.push(y);
        front.x.push(locate_front(row, &win, rule).map(|h| h.x));
    }
    front
}

impl Front {
    /// Number of rows.
    pub fn len(&self) -> usize {
        self.y.len()
    }

    /// True when no row was scanned.
    pub fn is_empty(&self) -> bool {
        self.y.is_empty()
    }

    /// Number of rows that found a front.
    pub fn found(&self) -> usize {
        self.x.iter().filter(|v| v.is_some()).count()
    }

    /// Row whose `y` is closest to `y_target`. `None` for an empty front.
    pub fn nearest_row(&self, y_target: f64) -> Option<usize> {
        let mut best: Option<(usize, f64)> = None;
        for (j, &y) in self.y.iter().enumerate() {
            let d = (y - y_target).abs();
            if best.is_none_or(|(_, bd)| d < bd) {
                best = Some((j, d));
            }
        }
        best.map(|(j, _)| j)
    }

    /// Transverse **roughness** of the front, in cells:
    /// `max |x(j−1) − 2 x(j) + x(j+1)| / Δx` over interior rows whose `|y − y0|`
    /// is within `band`.
    ///
    /// A smooth bow shock has a roughness of order the mesh's own discrete
    /// curvature; a carbuncle or an odd–even decoupling does not. Rows where any
    /// of the three positions is missing are skipped. Returns `0.0` when no
    /// triple qualifies — which a caller must not read as "smooth": check
    /// [`Front::found`].
    ///
    /// **This number has a noise floor**, and it is not small: a second
    /// difference amplifies the per-row position error of a sub-cell locator by
    /// up to a factor of four. Get the floor from
    /// [`crate::measure_front_noise`] rather than guessing it; that is the whole
    /// reason this crate exists.
    pub fn roughness_cells(&self, dx: f64, y0: f64, band: f64) -> f64 {
        let mut rough = 0.0f64;
        for j in 1..self.len().saturating_sub(1) {
            if (self.y[j] - y0).abs() > band {
                continue;
            }
            if let (Some(a), Some(b), Some(c)) = (self.x[j - 1], self.x[j], self.x[j + 1]) {
                rough = rough.max((a - 2.0 * b + c).abs() / dx);
            }
        }
        rough
    }

    /// **Asymmetry** of the front about `y = y0`, in cells: the largest
    /// `|x(y) − x(−y)| / Δx` over mirror pairs of rows.
    ///
    /// Pairs are matched by nearest `y`, so this works on a row grid that is
    /// only approximately symmetric; a pair whose mirror distance exceeds half a
    /// cell is skipped rather than compared against the wrong row, because
    /// comparing mismatched rows measures the shock's own curvature instead of
    /// its asymmetry. Rows with no front are skipped.
    pub fn asymmetry_cells(&self, dx: f64, y0: f64) -> f64 {
        let mut asym = 0.0f64;
        for (j, &y) in self.y.iter().enumerate() {
            let Some(xs) = self.x[j] else { continue };
            let y_mirror = 2.0 * y0 - y;
            let Some(jm) = self.nearest_row(y_mirror) else { continue };
            if jm == j || (self.y[jm] - y_mirror).abs() > 0.5 * dx {
                continue;
            }
            if let Some(xm) = self.x[jm] {
                asym = asym.max((xs - xm).abs() / dx);
            }
        }
        asym
    }
}
