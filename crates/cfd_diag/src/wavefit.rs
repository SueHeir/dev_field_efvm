//! **How big is each wave?**
//!
//! A fixed-wavenumber, multi-mode least-squares fit: given a field sampled on
//! cell centres and a list of wavenumbers the *physics* already fixes, report
//! the amplitude and phase of each one.
//!
//! Harvested from `examples/bench_shu_osher/main.rs`. Sibling of
//! [`crate::fit_even_parabola`]: both answer "what shape is this, given that I
//! already know the functional form?", which is the only kind of fit a
//! validation gate should be doing.
//!
//! # Why the wavenumbers are inputs and not parameters
//!
//! This is the whole design, and getting it wrong is a silent error rather than
//! a visible one.
//!
//! In every case this is for, the wavenumber is **known exactly** before the
//! solver runs. In Shu–Osher the pre-shock entropy wave has wavenumber `k1`,
//! and the exact jump relations give the post-shock entropy wavenumber
//! `k_e = k1 * u1 / u2` and the acoustic wavenumber `k_a = k1 * u1 / (u2 - a2)`;
//! in an odd–even duct the mode is fixed by the cell count. So what the
//! benchmark wants to measure is *how much amplitude the scheme kept at a
//! wavenumber it knows*.
//!
//! Fit the wavenumber too, and the fit will happily slide `k` onto whatever
//! ripple the scheme produced — numerical dispersion, a start-up transient, a
//! post-shock oscillation — and report a healthy amplitude for a wave that is
//! not the physical one. The gate then passes on a solution that lost the
//! entropy wave entirely. Holding `k` fixed makes the problem **linear** in the
//! unknowns, which is why there is a closed-form answer here and no iteration,
//! no initial guess and no convergence failure to mis-handle.
//!
//! # Why more than one mode at a time
//!
//! Two families that overlap over the whole window cannot be measured one at a
//! time. In Shu–Osher the entropy and acoustic waves coexist across the entire
//! post-shock region; fitting only the entropy mode leaves a residual as large
//! as the entropy amplitude itself, so a one-mode fit is not measuring the
//! entropy wave at all — it is measuring the sum of two things and calling it
//! one. Projecting onto a basis that spans **both** separates them, because the
//! least-squares normal equations account for their (non-zero) overlap on a
//! finite window.
//!
//! The corollary is a real limitation, stated in [`WaveFitError::Singular`]:
//! two wavenumbers that are nearly equal *on the given window* are not
//! separable at all, and this module says so rather than splitting an amplitude
//! arbitrarily between them.
//!
//! # The model
//!
//! ```text
//!   f(x) ≈ c0  [+ c1 (x − x_mid)]            trend
//!          + Σ_m  A_m cos(k_m x) + B_m sin(k_m x)
//! ```
//!
//! with `amp_m = hypot(A_m, B_m)` and `phase_m = atan2(B_m, A_m)`, so that
//! `A_m cos(k x) + B_m sin(k x) = amp_m cos(k_m x − phase_m)`.
//!
//! The trend term is not book-keeping either: on a post-shock plateau the mean
//! drifts, and without somewhere for that drift to go it lands in the lowest
//! wavenumber in the list and inflates its amplitude.
//!
//! Phases are only meaningful modulo `2π`; compare two of them with
//! [`wrap_pi`], never by subtraction alone.

/// What the fit is allowed to absorb besides the listed modes.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Trend {
    /// A constant only. Use when the window is short enough that a slope would
    /// be collinear with the longest mode in the list.
    Constant,
    /// Constant plus a slope in `x − x_mid`. The default, and what a post-shock
    /// plateau needs: the mean drifts across the window and the drift has to go
    /// somewhere other than into a mode amplitude.
    #[default]
    Linear,
}

impl Trend {
    /// Number of basis functions this trend contributes.
    fn n_basis(self) -> usize {
        match self {
            Trend::Constant => 1,
            Trend::Linear => 2,
        }
    }
}

/// One fitted mode, at a wavenumber the caller supplied.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WaveMode {
    /// The wavenumber this mode was fitted at — echoed back so a caller
    /// plotting or tabulating several modes cannot mis-pair them.
    pub k: f64,
    /// `hypot(cos_coeff, sin_coeff)`. Non-negative by construction.
    pub amp: f64,
    /// `atan2(sin_coeff, cos_coeff)`, in `(−π, π]`, such that the mode equals
    /// `amp * cos(k x − phase)`.
    pub phase: f64,
    /// Coefficient of `cos(k x)`.
    pub cos_coeff: f64,
    /// Coefficient of `sin(k x)`.
    pub sin_coeff: f64,
}

/// The result of a [`fit_waves`] call.
#[derive(Clone, Debug, PartialEq)]
pub struct WaveFit {
    /// One entry per wavenumber passed in, in the same order.
    pub modes: Vec<WaveMode>,
    /// Fitted mean of the field at `x_mid`.
    pub mean: f64,
    /// Fitted `d f / d x`. Exactly `0.0` for [`Trend::Constant`].
    pub slope: f64,
    /// Centre of the window the trend is expanded about.
    pub x_mid: f64,
    /// Samples that fell inside the window and went into the fit.
    pub n: usize,
    /// Basis columns that were **identically zero over the sampled positions**
    /// and were therefore pinned to a coefficient of exactly `0.0` instead of
    /// making the normal equations singular.
    ///
    /// Usually empty. The one case that matters in practice is an exactly
    /// Nyquist wavenumber `k = π/Δx` evaluated at cell centres
    /// `x_i = (i + ½)Δx`: then `cos(k x_i) ≡ 0` and `sin(k x_i) = (−1)^i`, so
    /// the checkerboard amplitude lives entirely in the sine and no cosine
    /// amplitude is observable. Pinning is the right answer there — the fit is
    /// still unique — but a caller must be able to *see* that half a mode was
    /// unidentifiable rather than infer it from a phase of exactly `±π/2`.
    ///
    /// Indices are into the basis in its declaration order: the trend columns
    /// first (1 for [`Trend::Constant`], 2 for [`Trend::Linear`]), then
    /// `cos, sin` for each wavenumber in the order supplied.
    pub pinned: Vec<usize>,
    /// RMS residual of the fit over those samples.
    ///
    /// **Read this.** It is the fit's own statement of whether the model
    /// describes the data: an `amp` is only a measurement if `rms` is small
    /// compared with it. A large `rms` with a confident-looking `amp` means the
    /// wavenumbers given were not the ones in the field.
    pub rms: f64,
}

impl WaveFit {
    /// Evaluate the fitted model at `x`. Useful for plotting the fit over the
    /// data, which is the cheapest way to see that `rms` is telling the truth.
    #[must_use]
    pub fn at(&self, x: f64) -> f64 {
        let mut v = self.mean + self.slope * (x - self.x_mid);
        for m in &self.modes {
            v += m.cos_coeff * (m.k * x).cos() + m.sin_coeff * (m.k * x).sin();
        }
        v
    }

    /// Amplitude of mode `i`, or `0.0` if there is no such mode. Convenience
    /// for a gate that reads one number out of a multi-mode fit.
    #[must_use]
    pub fn amp(&self, i: usize) -> f64 {
        self.modes.get(i).map_or(0.0, |m| m.amp)
    }
}

/// Why a fit could not be made. Every variant carries enough to say which input
/// was at fault, because all three are configuration errors in practice.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum WaveFitError {
    /// `x` and the field disagree in length.
    LengthMismatch { n_x: usize, n_f: usize },
    /// No modes were requested, or wavenumber `index` is not finite and
    /// positive. A zero wavenumber is rejected rather than silently aliased
    /// onto the trend's constant term.
    BadWavenumber { index: usize, k: f64 },
    /// The window held `n` samples but the model has `n_basis` free
    /// parameters, and this module insists on `n >= 4 * n_basis` before it will
    /// call a least-squares result a measurement. Widen the window, refine the
    /// grid, or fit fewer modes.
    TooFewSamples { n: usize, n_basis: usize, need: usize },
    /// The normal equations are singular at `column`: the basis is degenerate
    /// **on this window**. In practice that means two wavenumbers that are too
    /// close to separate over a window this short, a wavelength much longer
    /// than the window (indistinguishable from the trend), or one shorter than
    /// two samples (aliased). An amplitude split arbitrarily between
    /// indistinguishable modes would be a silent error, so there is no answer
    /// returned here.
    ///
    /// A column that is *identically* zero on the samples is not this error —
    /// it carries no information at all, so it is pinned to zero and reported
    /// in [`WaveFit::pinned`]. `Singular` is for two columns the window cannot
    /// tell apart.
    Singular { column: usize },
}

impl std::fmt::Display for WaveFitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WaveFitError::LengthMismatch { n_x, n_f } => {
                write!(f, "wave fit: {n_x} positions but {n_f} field values")
            }
            WaveFitError::BadWavenumber { index, k } => {
                write!(f, "wave fit: wavenumber {index} is {k}, which is not finite and positive")
            }
            WaveFitError::TooFewSamples { n, n_basis, need } => write!(
                f,
                "wave fit: window holds {n} samples for a {n_basis}-parameter model; \
                 need at least {need}"
            ),
            WaveFitError::Singular { column } => write!(
                f,
                "wave fit: normal equations are singular at column {column}; the requested \
                 wavenumbers are not separable on this window"
            ),
        }
    }
}

impl std::error::Error for WaveFitError {}

/// Least-squares fit of `f` against a trend plus one `(cos, sin)` pair per
/// supplied wavenumber, over the samples whose position lies in `[lo, hi]`
/// inclusive.
///
/// `k` holds the wavenumbers, which are **inputs**: nothing here fits a
/// wavenumber (see the module docs for why). Modes come back in the order given.
///
/// `x` need not be sorted or uniformly spaced — only the window test and the
/// basis evaluation depend on it — but an unequally sampled window weights the
/// dense part of it more heavily, which is a property of least squares and not
/// of this function.
///
/// # Example
/// ```
/// use cfd_diag::{fit_waves, Trend};
/// let k = [13.0_f64, 29.0];
/// let x: Vec<f64> = (0..2000).map(|i| (i as f64 + 0.5) / 2000.0 * 4.0).collect();
/// let f: Vec<f64> = x
///     .iter()
///     .map(|&x| 2.0 + 0.3 * (k[0] * x - 0.7).cos() + 0.1 * (k[1] * x + 1.9).cos())
///     .collect();
/// let fit = fit_waves(&x, &f, &k, 0.5, 3.5, Trend::Linear).unwrap();
/// assert!((fit.modes[0].amp - 0.3).abs() < 1e-6);
/// assert!((fit.modes[1].amp - 0.1).abs() < 1e-6);
/// ```
pub fn fit_waves(
    x: &[f64],
    f: &[f64],
    k: &[f64],
    lo: f64,
    hi: f64,
    trend: Trend,
) -> Result<WaveFit, WaveFitError> {
    if x.len() != f.len() {
        return Err(WaveFitError::LengthMismatch { n_x: x.len(), n_f: f.len() });
    }
    if k.is_empty() {
        return Err(WaveFitError::BadWavenumber { index: 0, k: f64::NAN });
    }
    for (i, &ki) in k.iter().enumerate() {
        if !ki.is_finite() || ki <= 0.0 {
            return Err(WaveFitError::BadWavenumber { index: i, k: ki });
        }
    }

    let n_trend = trend.n_basis();
    let n_basis = n_trend + 2 * k.len();
    let need = 4 * n_basis;

    let idx: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    if idx.len() < need {
        return Err(WaveFitError::TooFewSamples { n: idx.len(), n_basis, need });
    }

    let x_mid = 0.5 * (lo + hi);
    let mut g = vec![0.0f64; n_basis];
    let basis = |xi: f64, g: &mut [f64]| {
        g[0] = 1.0;
        if n_trend == 2 {
            g[1] = xi - x_mid;
        }
        for (m, &km) in k.iter().enumerate() {
            g[n_trend + 2 * m] = (km * xi).cos();
            g[n_trend + 2 * m + 1] = (km * xi).sin();
        }
    };

    // Normal equations, assembled as a dense `n_basis x n_basis` Gram matrix
    // plus a right-hand side. Tiny: n_basis is 3-4 for one mode, 5-6 for two.
    let mut gram = vec![0.0f64; n_basis * n_basis];
    let mut rhs = vec![0.0f64; n_basis];
    for &i in &idx {
        basis(x[i], &mut g);
        for r in 0..n_basis {
            let gr = g[r];
            for c in 0..n_basis {
                gram[r * n_basis + c] += gr * g[c];
            }
            rhs[r] += gr * f[i];
        }
    }

    // A basis column whose squared norm over the samples is negligible against
    // the largest column's is not merely ill-conditioned: it is zero on every
    // sample, so the data constrains its coefficient to nothing and the model
    // is unique with that coefficient set to zero. Pin it and solve the rest.
    // (See `WaveFit::pinned`: the exactly-Nyquist cosine is this case.) Doing
    // it here, before elimination, is what keeps `Singular` meaning "two
    // columns this window cannot separate".
    let max_diag =
        (0..n_basis).map(|r| gram[r * n_basis + r]).fold(0.0f64, f64::max).max(f64::MIN_POSITIVE);
    let pinned: Vec<usize> =
        (0..n_basis).filter(|&r| gram[r * n_basis + r] <= 1e-20 * max_diag).collect();
    let active: Vec<usize> =
        (0..n_basis).filter(|r| !pinned.contains(r)).collect();
    if active.is_empty() {
        return Err(WaveFitError::Singular { column: 0 });
    }

    // Reduced augmented system over the active columns.
    let na = active.len();
    let w = na + 1;
    let mut a = vec![0.0f64; na * w];
    for (r, &rr) in active.iter().enumerate() {
        for (c, &cc) in active.iter().enumerate() {
            a[r * w + c] = gram[rr * n_basis + cc];
        }
        a[r * w + na] = rhs[rr];
    }

    // Gauss-Jordan with partial pivoting, reducing to a diagonal. The
    // singularity test is scaled by the system's own largest diagonal, so it is
    // a conditioning test rather than a units test: the normal-equation entries
    // grow like `n |g|^2`, and a fixed absolute floor would wave through a
    // basis that is degenerate to every digit an f64 has.
    let a_scale =
        (0..na).map(|r| a[r * w + r].abs()).fold(0.0f64, f64::max).max(f64::MIN_POSITIVE);
    for col in 0..na {
        let piv = (col..na)
            .max_by(|&p, &q| a[p * w + col].abs().total_cmp(&a[q * w + col].abs()))
            .expect("non-empty pivot range");
        if piv != col {
            for c in col..w {
                a.swap(col * w + c, piv * w + c);
            }
        }
        if a[col * w + col].abs() <= 1e-12 * a_scale {
            return Err(WaveFitError::Singular { column: active[col] });
        }
        let d = a[col * w + col];
        for r in 0..na {
            if r == col {
                continue;
            }
            let fac = a[r * w + col] / d;
            if fac == 0.0 {
                continue;
            }
            for c in col..w {
                a[r * w + c] -= fac * a[col * w + c];
            }
        }
    }
    let mut c = vec![0.0f64; n_basis];
    for (r, &rr) in active.iter().enumerate() {
        c[rr] = a[r * w + na] / a[r * w + r];
    }

    let mut ss = 0.0;
    for &i in &idx {
        basis(x[i], &mut g);
        let model: f64 = (0..n_basis).map(|r| c[r] * g[r]).sum();
        ss += (f[i] - model) * (f[i] - model);
    }

    Ok(WaveFit {
        modes: k
            .iter()
            .enumerate()
            .map(|(m, &km)| {
                let (ca, sa) = (c[n_trend + 2 * m], c[n_trend + 2 * m + 1]);
                WaveMode {
                    k: km,
                    amp: ca.hypot(sa),
                    phase: sa.atan2(ca),
                    cos_coeff: ca,
                    sin_coeff: sa,
                }
            })
            .collect(),
        mean: c[0],
        slope: if n_trend == 2 { c[1] } else { 0.0 },
        x_mid,
        n: idx.len(),
        pinned,
        rms: (ss / idx.len() as f64).sqrt(),
    })
}

/// Wrap a phase difference into `(−π, π]`.
///
/// Phases from [`fit_waves`] are angles, so `phase_a − phase_b` is only
/// meaningful wrapped: an unwrapped difference of `6.2` rad is a difference of
/// `−0.08` rad, and a gate comparing the raw subtraction against a small
/// tolerance fails a solution that is in fact in phase. That is the reason this
/// lives here rather than in each caller.
#[must_use]
pub fn wrap_pi(d: f64) -> f64 {
    use std::f64::consts::{PI, TAU};
    if !d.is_finite() {
        return d;
    }
    let mut r = d % TAU;
    if r > PI {
        r -= TAU;
    } else if r <= -PI {
        r += TAU;
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    const KE: f64 = 13.0;
    const KA: f64 = 31.0;

    fn grid(n: usize, x_hi: f64) -> Vec<f64> {
        (0..n).map(|i| (i as f64 + 0.5) / n as f64 * x_hi).collect()
    }

    /// Two overlapping modes on a drifting mean — the Shu–Osher post-shock
    /// window, idealised.
    fn two_mode(x: &[f64], ae: f64, pe: f64, aa: f64, pa: f64) -> Vec<f64> {
        x.iter()
            .map(|&x| {
                3.5 + 0.8 * (x - 2.5) + ae * (KE * x - pe).cos() + aa * (KA * x - pa).cos()
            })
            .collect()
    }

    #[test]
    fn recovers_both_amplitudes_and_phases_exactly() {
        let x = grid(4000, 5.0);
        let (ae, pe, aa, pa) = (0.35, 0.9, 0.12, -2.1);
        let f = two_mode(&x, ae, pe, aa, pa);
        let fit = fit_waves(&x, &f, &[KE, KA], 0.5, 4.5, Trend::Linear).unwrap();

        assert!((fit.modes[0].amp - ae).abs() < 1e-9, "amp_e = {}", fit.modes[0].amp);
        assert!((fit.modes[1].amp - aa).abs() < 1e-9, "amp_a = {}", fit.modes[1].amp);
        assert!(wrap_pi(fit.modes[0].phase - pe).abs() < 1e-9, "phase_e = {}", fit.modes[0].phase);
        assert!(wrap_pi(fit.modes[1].phase - pa).abs() < 1e-9, "phase_a = {}", fit.modes[1].phase);
        assert!((fit.slope - 0.8).abs() < 1e-9, "slope = {}", fit.slope);
        assert!(fit.rms < 1e-10, "rms = {:.3e} on an exactly representable model", fit.rms);
        assert_eq!(fit.modes[0].k, KE);
        assert_eq!(fit.modes[1].k, KA);
        assert!(fit.pinned.is_empty(), "nothing should be pinned here: {:?}", fit.pinned);
    }

    /// The reason the fit is multi-mode: drop the second family and the first
    /// one's amplitude is wrong by an amount comparable to the second's.
    #[test]
    fn one_mode_fit_is_contaminated_by_the_other_family() {
        let x = grid(4000, 5.0);
        let (ae, aa) = (0.35, 0.12);
        let f = two_mode(&x, ae, 0.9, aa, -2.1);
        let both = fit_waves(&x, &f, &[KE, KA], 0.5, 4.5, Trend::Linear).unwrap();
        let only_e = fit_waves(&x, &f, &[KE], 0.5, 4.5, Trend::Linear).unwrap();

        assert!((both.modes[0].amp - ae).abs() < 1e-9);
        // The single-mode fit leaves the whole acoustic family in the residual.
        assert!(
            only_e.rms > 0.3 * aa,
            "one-mode rms {:.4e} should carry the dropped family (amp {aa})",
            only_e.rms
        );
        assert!(both.rms < 1e-10);
    }

    #[test]
    fn at_reproduces_the_fit() {
        let x = grid(2000, 5.0);
        let f = two_mode(&x, 0.3, 0.2, 0.1, 1.0);
        let fit = fit_waves(&x, &f, &[KE, KA], 0.5, 4.5, Trend::Linear).unwrap();
        for &xi in x.iter().filter(|&&xi| (0.5..=4.5).contains(&xi)) {
            let i = x.iter().position(|&v| v == xi).unwrap();
            assert!((fit.at(xi) - f[i]).abs() < 1e-9);
        }
    }

    #[test]
    fn window_is_respected() {
        let x = grid(4000, 5.0);
        let f = two_mode(&x, 0.3, 0.0, 0.1, 0.0);
        let fit = fit_waves(&x, &f, &[KE, KA], 1.0, 2.0, Trend::Linear).unwrap();
        let expect = x.iter().filter(|&&xi| (1.0..=2.0).contains(&xi)).count();
        assert_eq!(fit.n, expect);
        assert!((fit.x_mid - 1.5).abs() < 1e-15);
    }

    #[test]
    fn constant_trend_zeroes_the_slope() {
        let x = grid(4000, 5.0);
        let f: Vec<f64> =
            x.iter().map(|&x| 2.0 + 0.3 * (KE * x).cos()).collect();
        let fit = fit_waves(&x, &f, &[KE], 0.5, 4.5, Trend::Constant).unwrap();
        assert_eq!(fit.slope, 0.0);
        assert!((fit.mean - 2.0).abs() < 1e-9);
        assert!((fit.modes[0].amp - 0.3).abs() < 1e-9);
    }

    #[test]
    fn too_few_samples_is_an_error_not_a_number() {
        let x = grid(4000, 5.0);
        let f = two_mode(&x, 0.3, 0.0, 0.1, 0.0);
        // Six parameters for two modes + linear trend => need 24 samples.
        let err = fit_waves(&x, &f, &[KE, KA], 2.0, 2.002, Trend::Linear).unwrap_err();
        match err {
            WaveFitError::TooFewSamples { n, n_basis, need } => {
                assert!(n < need);
                assert_eq!(n_basis, 6);
                assert_eq!(need, 24);
            }
            other => panic!("wrong error: {other:?}"),
        }
    }

    #[test]
    fn rejects_bad_wavenumbers_and_mismatched_lengths() {
        let x = grid(400, 5.0);
        let f = two_mode(&x, 0.3, 0.0, 0.1, 0.0);
        assert_eq!(
            fit_waves(&x, &f[..399], &[KE], 0.0, 5.0, Trend::Linear).unwrap_err(),
            WaveFitError::LengthMismatch { n_x: 400, n_f: 399 }
        );
        assert!(matches!(
            fit_waves(&x, &f, &[], 0.0, 5.0, Trend::Linear).unwrap_err(),
            WaveFitError::BadWavenumber { index: 0, .. }
        ));
        assert!(matches!(
            fit_waves(&x, &f, &[KE, 0.0], 0.0, 5.0, Trend::Linear).unwrap_err(),
            WaveFitError::BadWavenumber { index: 1, .. }
        ));
        assert!(matches!(
            fit_waves(&x, &f, &[KE, f64::NAN], 0.0, 5.0, Trend::Linear).unwrap_err(),
            WaveFitError::BadWavenumber { index: 1, .. }
        ));
    }

    /// Two wavenumbers that are identical are not separable, and the module
    /// says so instead of splitting the amplitude between them.
    #[test]
    fn duplicate_wavenumbers_are_singular() {
        let x = grid(4000, 5.0);
        let f = two_mode(&x, 0.3, 0.0, 0.1, 0.0);
        assert!(matches!(
            fit_waves(&x, &f, &[KE, KE], 0.5, 4.5, Trend::Linear).unwrap_err(),
            WaveFitError::Singular { .. }
        ));
    }

    /// An odd-even (Nyquist) mode: the thing `bench_carbuncle`'s duct needs.
    /// `k = pi / dx` alternates +1, -1 on cell centres, so the amplitude of the
    /// checkerboard is directly readable.
    #[test]
    fn measures_an_odd_even_mode() {
        let n = 400;
        let dx = 1.0 / n as f64;
        let x = grid(n, 1.0);
        let k_nyq = std::f64::consts::PI / dx;
        let amp = 1e-3;
        // cos(k_nyq * x_i) with x_i = (i+0.5) dx is cos(pi i + pi/2) = 0, so the
        // checkerboard lives entirely in the sine: sin(pi i + pi/2) = (-1)^i.
        let f: Vec<f64> =
            (0..n).map(|i| 1.0 + amp * if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
        let fit = fit_waves(&x, &f, &[k_nyq], 0.0, 1.0, Trend::Constant).unwrap();
        // The cosine half of a Nyquist mode is identically zero on cell
        // centres, so it is pinned rather than making the system singular.
        assert_eq!(fit.pinned, vec![1], "expected the cos column to be pinned");
        assert_eq!(fit.modes[0].cos_coeff, 0.0);
        assert!((fit.modes[0].amp - amp).abs() < 1e-12, "amp = {:.6e}", fit.modes[0].amp);
        assert!((fit.mean - 1.0).abs() < 1e-12);
        assert!(fit.rms < 1e-14, "rms = {:.3e}", fit.rms);
    }

    #[test]
    fn wrap_pi_wraps() {
        use std::f64::consts::{PI, TAU};
        assert!((wrap_pi(0.3) - 0.3).abs() < 1e-15);
        assert!((wrap_pi(TAU + 0.3) - 0.3).abs() < 1e-15);
        assert!((wrap_pi(-TAU - 0.3) + 0.3).abs() < 1e-15);
        assert!((wrap_pi(6.2) + (TAU - 6.2)).abs() < 1e-15);
        assert!((wrap_pi(PI) - PI).abs() < 1e-15);
        assert!((wrap_pi(-PI) - PI).abs() < 1e-15);
        assert!((wrap_pi(3.0 * PI) - PI).abs() < 1e-14);
        assert!(wrap_pi(f64::NAN).is_nan());
    }
}
