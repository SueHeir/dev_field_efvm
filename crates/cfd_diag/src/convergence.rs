//! Did it converge, and at what order?
//!
//! Every ladder in this repository asks the same three questions, and before
//! this module every ladder answered them in its own hand-written code:
//!
//! 1. **Compare a fine field against a coarse one.** A self-generated
//!    reference is only usable if the comparison introduces no interpolation
//!    error of its own, so the reference grid is an exact integer multiple of
//!    every ladder level and the reference is *block averaged* onto each level.
//!    That is [`restrict`].
//! 2. **Reduce the difference to one number.** Two conventions are in use and
//!    both are right for their source: an [`l1_error`] (`sum |a-b| dx`, a
//!    genuine L1 norm over the domain) and a [`frac_error`] (`(1/N) sum |a-b|`,
//!    Woodward & Colella's "fractional error", which is the L1 norm divided by
//!    the domain length).
//! 3. **Fit an exponent through the ladder.** That is [`log_log_slope`], and
//!    [`fitted_order`] which is the same fit against cell count `N` with the
//!    sign flipped so that a converging ladder reports a *positive* order.
//!
//! And one question only `bench_stokes_first` was asking, whose absence was the
//! documented cause of that benchmark's gate-2 FAIL:
//!
//! 4. **Is the ladder still measuring the scheme at all?** A self-convergence
//!    ladder ends in one of two completely different ways, and conflating them
//!    is how a round-off artefact gets fitted as if it were physics. See
//!    [`screen_rungs`].
//!
//! # Provenance
//!
//! | here | harvested from |
//! |---|---|
//! | [`restrict`] | `bench_shu_osher::restrict`, `bench_blast_waves::block_average`, `bench_shu_osher` (single-resolution) `block_average` — three copies of the same six lines |
//! | [`l1_error`] | `bench_shu_osher::l1_error` |
//! | [`frac_error`] | `bench_blast_waves::frac_error` (W&C 1984 eq. for epsilon) |
//! | [`fitted_order`] | `bench_shu_osher::fitted_order` and `bench_blast_waves::fitted_order`, which were **verbatim** duplicates, plus `bench_cfl_consistency`'s Python copy |
//! | [`log_log_slope`] | `bench_low_mach::log_log_slope`, including its planted-exponent unit test |
//! | [`screen_rungs`] | `bench_stokes_first::sweep.py::screen_rungs` and its three `BAND_TIME_*` constants |
//!
//! The Python mirror of this module, for the `sweep.py` drivers that recompute
//! each gate independently, is `examples/_sweeplib/convergence.py`. The two are
//! deliberately separate implementations of one written-down rule — that
//! independence is the cross-check `bench_shu_osher` and `bench_stokes_first`
//! both rely on — but they must stay in step, so each ships the same three
//! ladder tests.
//!
//! # The one numerical choice made here
//!
//! The harvested fits were written two ways: the normal-equation form
//! `(m*Sxy - Sx*Sy) / (m*Sxx - Sx*Sx)` (`bench_shu_osher`,
//! `bench_blast_waves`, `bench_low_mach`, `bench_cfl_consistency`) and the
//! mean-centred form `sum (x-xbar)(y-ybar) / sum (x-xbar)^2`
//! (`bench_stokes_first::fit_slope`). They are the same estimator and differ
//! only in round-off, but the centred form is the conditioned one: the
//! normal-equation numerator is a difference of two large nearly equal
//! products, and `log N` over a ladder is a short span far from zero, which is
//! exactly the regime where that cancellation bites.
//!
//! This module uses the **centred** form. The affected benchmarks' committed
//! orders were re-derived from their committed records with it and agree to
//! every published digit; see
//! `docs/migrations/verification-convergence-2026-12-05.md`.

/// Conservative block average of a fine uniform field onto a coarse uniform
/// grid: coarse cell `i` is the arithmetic mean of the `k = fine.len() /
/// n_coarse` fine cells it contains.
///
/// # The divisibility precondition is the point, not an inconvenience
///
/// `fine.len()` must be an exact multiple of `n_coarse`. That is not a
/// limitation of the implementation — it is the reason this operator is worth
/// having. On uniform grids with an integer refinement ratio the block average
/// is *exactly* the cell average of the fine solution over the coarse cell, so
/// comparing a ladder level against a restricted reference introduces **no
/// interpolation error at all**; any interpolating restriction would add an
/// error of its own order to a measurement whose whole purpose is to resolve
/// the order. It is also conservative: `sum(restrict(f, n)) * (L/n) ==
/// sum(f) * (L/f.len())` up to round-off.
///
/// This is why `bench_shu_osher` and `bench_blast_waves` both choose ladders
/// that are powers of two times a base (200 -> 400 -> 800 -> 1600 -> 3200 ->
/// 6400), and it is Woodward & Colella's own "appropriate average over values
/// from the special 3096-zone run" (JCP 54 (1984) 115, p. 143).
///
/// # Panics
///
/// If `n_coarse` is zero, or if `fine.len()` is not an exact multiple of
/// `n_coarse`. A silent fallback here would turn a grid-setup mistake into a
/// convergence result, so use [`restrict_checked`] if you want to recover.
pub fn restrict(fine: &[f64], n_coarse: usize) -> Vec<f64> {
    match restrict_checked(fine, n_coarse) {
        Ok(v) => v,
        Err(e) => panic!("{e}"),
    }
}

/// [`restrict`], but reporting the precondition failure instead of panicking.
pub fn restrict_checked(fine: &[f64], n_coarse: usize) -> Result<Vec<f64>, RestrictError> {
    // `n_coarse == 0` first: `usize::is_multiple_of(0)` is `self == 0`, so an
    // empty field would otherwise be "restricted" onto zero cells.
    if n_coarse == 0 || !fine.len().is_multiple_of(n_coarse) {
        return Err(RestrictError { n_fine: fine.len(), n_coarse });
    }
    let k = fine.len() / n_coarse;
    Ok((0..n_coarse).map(|i| fine[i * k..(i + 1) * k].iter().sum::<f64>() / k as f64).collect())
}

/// The fine grid cannot be block averaged onto the coarse one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RestrictError {
    /// Number of fine cells offered.
    pub n_fine: usize,
    /// Number of coarse cells asked for.
    pub n_coarse: usize,
}

impl std::fmt::Display for RestrictError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.n_coarse == 0 {
            return write!(f, "cannot restrict {} fine cells onto 0 coarse cells", self.n_fine);
        }
        write!(
            f,
            "reference grid {} is not an integer multiple of the coarse grid {} \
             (remainder {}); an exact block average is the only restriction that \
             adds no error of its own to an order measurement, so pick ladder \
             levels that divide the reference",
            self.n_fine,
            self.n_coarse,
            self.n_fine % self.n_coarse
        )
    }
}

impl std::error::Error for RestrictError {}

/// L1 error between two fields on the *same* grid: `sum_i |a_i - b_i| * dx`.
///
/// A norm over the domain, so it is comparable between resolutions without
/// rescaling — which is what makes its ladder slope an order.
///
/// # Panics
///
/// If the two fields have different lengths. Comparing a ladder level against a
/// reference of a different size is the mistake [`restrict`] exists to prevent,
/// and quietly truncating to the shorter one would hide it.
pub fn l1_error(a: &[f64], b: &[f64], dx: f64) -> f64 {
    assert_eq!(a.len(), b.len(), "l1_error on fields of different length");
    a.iter().zip(b).map(|(p, q)| (p - q).abs()).sum::<f64>() * dx
}

/// Woodward & Colella's fractional error, `eps = (1/N) sum_i |a_i - b_i|`
/// (JCP 54 (1984) 115, p. 143), which is [`l1_error`] divided by the domain
/// length.
///
/// It is written as `sum / N` rather than as `l1_error(a, b, 1.0 / n)` on
/// purpose: on a unit domain those two differ in the last bit, and
/// `bench_blast_waves` compares its epsilon against digits transcribed from the
/// paper's Table I, so the arithmetic is kept exactly as the benchmark
/// published it.
///
/// # Panics
///
/// If the two fields have different lengths, or either is empty.
pub fn frac_error(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "frac_error on fields of different length");
    assert!(!a.is_empty(), "frac_error on an empty field");
    a.iter().zip(b).map(|(p, q)| (p - q).abs()).sum::<f64>() / a.len() as f64
}

/// Least-squares slope of `log y` against `log x` — the exponent `p` in
/// `y ~ C x^p`.
///
/// Mean-centred, which is the conditioned form of the fit; see the module
/// documentation for why that choice is made here rather than the
/// normal-equation form the harvested copies used.
///
/// # Panics
///
/// If the two series have different lengths, if there are fewer than two
/// points, or if any value is not strictly positive. A non-positive error is
/// not a small error, it is a measurement that did not happen (an identical
/// pair of fields, a sign bug, a zero `dx`), and `ln` of it would poison the
/// fit with a `NaN` or `-inf` that reads downstream as a spectacular order.
pub fn log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len(), "log_log_slope on series of different length");
    assert!(xs.len() >= 2, "log_log_slope needs at least two points, got {}", xs.len());
    assert!(
        xs.iter().chain(ys).all(|v| *v > 0.0 && v.is_finite()),
        "log_log_slope needs strictly positive finite values; a zero or negative \
         entry means the measurement failed, not that it was very accurate"
    );
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let n = lx.len() as f64;
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum();
    let den: f64 = lx.iter().map(|a| (a - mx) * (a - mx)).sum();
    assert!(den > 0.0, "log_log_slope needs at least two distinct x values");
    num / den
}

/// Observed order of accuracy from a refinement ladder: the least-squares slope
/// of `-log(err)` against `log(N)`.
///
/// Sign convention: a ladder whose error falls as the grid refines reports a
/// **positive** order, so `fitted_order` is exactly `-log_log_slope` with `N`
/// as the abscissa. Use [`log_log_slope`] directly when the abscissa is a mesh
/// *spacing* or a time step (error falls as it shrinks, so the slope is already
/// positive) or a physical parameter such as a Mach number.
///
/// # Panics
///
/// As [`log_log_slope`].
pub fn fitted_order(ns: &[usize], errs: &[f64]) -> f64 {
    let xs: Vec<f64> = ns.iter().map(|n| *n as f64).collect();
    -log_log_slope(&xs, errs)
}

// ─── The per-rung ladder screen ─────────────────────────────────────────────

/// Default per-rung noise floor: every retained consecutive difference must
/// exceed this. `bench_stokes_first`'s declared value (its README 4.2), chosen
/// for a profile normalised to O(1) in f64.
pub const NOISE_FLOOR: f64 = 1.0e-12;

/// Default minimum decay per rung. See [`RungScreen::ratio_min`] for why this
/// number must be re-derived by any benchmark that adopts the screen, rather
/// than inherited.
pub const RATIO_MIN: f64 = 4.0;

/// Default minimum number of rungs that must survive the screen before an order
/// is reported at all.
pub const MIN_RUNGS: usize = 3;

/// The declared thresholds of the per-rung screen.
///
/// # `ratio_min` is not a universal constant
///
/// `bench_stokes_first` uses `4.0` because its ladder refines `dt` by a factor
/// of two and its pass band for the SSP-RK3 integrator is `[2.70, 3.30]`:
/// `2^2 = 4` is a *local order 2*, strictly outside that band. So a rung can
/// survive the screen and still fail the gate, which is the property that makes
/// the screen honest — it cannot manufacture a pass. A benchmark with a
/// different refinement factor, or a band that reaches below order 2, must
/// re-derive its own `ratio_min` the same way. Inheriting `4.0` into a ladder
/// whose band is `[1.70, 2.30]` would discard rungs that are passing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RungScreen {
    /// A consecutive difference at or below this is round-off, not signal.
    pub noise_floor: f64,
    /// A rung must decay by at least this factor to count as converging.
    pub ratio_min: f64,
    /// Fewer surviving rungs than this and no order is measurable.
    pub min_rungs: usize,
}

impl Default for RungScreen {
    fn default() -> Self {
        RungScreen { noise_floor: NOISE_FLOOR, ratio_min: RATIO_MIN, min_rungs: MIN_RUNGS }
    }
}

/// What the screen found. The three variants are three *different verdicts* for
/// the caller, and keeping them apart is the whole purpose of this type.
#[derive(Debug, Clone, PartialEq)]
pub enum Verdict {
    /// Enough rungs survive: fit the order over `diffs[..n_kept]`.
    Fit {
        /// Number of leading rungs to fit.
        n_kept: usize,
        /// Total number of rungs offered.
        n_total: usize,
    },
    /// The ladder stopped converging while still **above** the floor. This is a
    /// real failure of the scheme and the caller must **FAIL** the gate; it is
    /// never discarded.
    Stall {
        /// Index (0-based) of the rung that did not decay.
        rung: usize,
        /// The previous rung's difference.
        prev: f64,
        /// This rung's difference.
        this: f64,
        /// `prev / this`.
        ratio: f64,
        /// `log2(ratio)` — the local order actually achieved.
        local_order: f64,
    },
    /// Too few rungs survive the floor test for an order to mean anything. The
    /// caller should **WITHHOLD**, not fail: nothing has been measured, so
    /// nothing has been disproved. Widen the ladder (coarser levels) or raise
    /// the signal (coarser grid, longer time) and re-run.
    TooFewRungs {
        /// How many survived.
        n_kept: usize,
        /// How many were offered.
        n_total: usize,
        /// The threshold that was not met.
        min_rungs: usize,
    },
}

/// The outcome of [`screen_rungs`]: a verdict, plus a human-readable account of
/// every rung that was thrown away.
#[derive(Debug, Clone, PartialEq)]
pub struct RungScan {
    /// What to do.
    pub verdict: Verdict,
    /// Number of leading rungs that survived the floor test, whatever the
    /// verdict. `diffs[..n_kept]` is the fittable part of the ladder.
    pub n_kept: usize,
    /// One line per discarded rung, for the gate log. A gate that silently
    /// drops data is not evidence.
    pub notes: Vec<String>,
}

impl RungScan {
    /// `true` only for [`Verdict::Fit`].
    pub fn is_fit(&self) -> bool {
        matches!(self.verdict, Verdict::Fit { .. })
    }

    /// The message a gate should print when the ladder stalled above the floor,
    /// or `None` if it did not.
    pub fn stall_message(&self, screen: &RungScreen) -> Option<String> {
        match self.verdict {
            Verdict::Stall { rung, prev, this, ratio, local_order } => Some(format!(
                "the ladder stopped converging ABOVE the floor: rung {} is {:.4e} \
                 against rung {}'s {:.4e}, a decay ratio of {:.3} < {} (local order \
                 {:.3}) while both are above the {:.0e} floor. That is a convergence \
                 failure, not round-off, and is not discarded",
                rung + 1,
                this,
                rung,
                prev,
                ratio,
                screen.ratio_min,
                local_order,
                screen.noise_floor
            )),
            _ => None,
        }
    }
}

/// Apply the per-rung screen to one self-convergence ladder.
///
/// `diffs[i]` is the normalised difference between ladder levels `i` and
/// `i + 1`, ordered **coarsest first**, so a converging ladder has `diffs`
/// decreasing by about `r^p` per rung for a refinement factor `r`.
///
/// # Why this exists
///
/// Two completely different things end a self-convergence ladder, and
/// `bench_stokes_first`'s gate 2 FAILed because its predecessor rule could not
/// tell them apart — it tested only the *largest* difference against the floor,
/// so a rung already sitting in round-off was fitted along with the real ones
/// and dragged the slope down out of the band.
///
/// * **Round-off saturation.** Once consecutive levels differ by a few ulp of
///   the field, the difference stops shrinking: that rung is measuring f64
///   arithmetic, not the scheme. It is *discarded*, and so is every finer rung
///   — the step count only grows from there, so a ladder cannot climb back off
///   the floor.
/// * **A genuine convergence stall.** A rung that stops decaying while still
///   well above the floor is a real defect. It is *not* discarded; the caller
///   fails the gate. Discarding it would be exactly the band-widening this
///   repository forbids.
///
/// The order of the two tests matters: the floor is checked first, so a rung
/// below the floor ends the ladder quietly even if its ratio is also poor —
/// which it almost always is, since a saturated difference stops decaying by
/// construction.
pub fn screen_rungs(diffs: &[f64], screen: &RungScreen) -> RungScan {
    let mut notes: Vec<String> = Vec::new();
    let n_total = diffs.len();
    for (i, d) in diffs.iter().copied().enumerate() {
        if d.is_nan() {
            notes.push(format!(
                "rung {} discarded: difference is NaN, so neither it nor any finer \
                 rung measures anything",
                i + 1
            ));
            return finish(i, n_total, notes, screen);
        }
        if d <= 0.0 || d < screen.noise_floor {
            notes.push(format!(
                "rung {} discarded: difference {:.4e} is below the {:.0e} round-off \
                 floor, so it and every finer rung measure arithmetic, not the scheme",
                i + 1,
                d,
                screen.noise_floor
            ));
            return finish(i, n_total, notes, screen);
        }
        if i == 0 {
            continue;
        }
        let ratio = diffs[i - 1] / d;
        if ratio < screen.ratio_min {
            return RungScan {
                verdict: Verdict::Stall {
                    rung: i,
                    prev: diffs[i - 1],
                    this: d,
                    ratio,
                    local_order: ratio.log2(),
                },
                n_kept: i,
                notes,
            };
        }
    }
    finish(n_total, n_total, notes, screen)
}

fn finish(n_kept: usize, n_total: usize, notes: Vec<String>, screen: &RungScreen) -> RungScan {
    let verdict = if n_kept < screen.min_rungs {
        Verdict::TooFewRungs { n_kept, n_total, min_rungs: screen.min_rungs }
    } else {
        Verdict::Fit { n_kept, n_total }
    };
    RungScan { verdict, n_kept, notes }
}
