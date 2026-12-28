//! A steadiness test on scalar histories, measured in flow-throughs instead of samples.

/// The rule of [`SettledTest`].
///
/// It cannot see a drift slower than the tolerance per window: with the defaults, a value
/// that keeps moving by 0.09 % per flow-through passes.
#[derive(Clone, Copy, Debug)]
pub struct SettledRule {
    /// Length of the window, in flow-throughs.
    pub window: f64,
    /// Largest spread of each value over the window, relative to its mean.
    pub tolerance: f64,
    /// Growth of the asymmetry from one window to the next that counts as growing.
    pub growth: f64,
    /// No verdict before this many flow-throughs, nor before two windows.
    pub earliest: f64,
    /// A run that has not settled by then never will.
    pub latest: f64,
}

impl Default for SettledRule {
    fn default() -> Self {
        Self { window: 5.0, tolerance: 5.0e-3, growth: 1.05, earliest: 8.0, latest: 100.0 }
    }
}

/// The largest of `values` and zero, or NaN if one of them is missing: `f64::max` would drop it.
pub fn largest(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(0.0, |a: f64, b| if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) })
}

/// What [`SettledTest::push`] says about the run so far.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Settled {
    NotYet,
    Yes,
    /// The run reached [`SettledRule::latest`] without settling.
    Never,
}

#[derive(Clone, Copy, Debug)]
struct Sample<const N: usize> {
    at: f64,
    values: [f64; N],
    asymmetry: f64,
}

/// Decides whether a flow with `N` watched values has settled.
///
/// It has when every value stays within the tolerance over the last window, and the
/// asymmetry is known in the last two and not growing towards the tolerance. A symmetric
/// flow can look constant for a long time while an asymmetry grows out of round-off. Its
/// growth, carried on to [`SettledRule::latest`], tells whether that will matter.
#[derive(Clone, Debug)]
pub struct SettledTest<const N: usize> {
    rule: SettledRule,
    samples: std::collections::VecDeque<Sample<N>>,
}

impl<const N: usize> SettledTest<N> {
    /// # Panics
    /// If the first verdict would come before two windows are full.
    pub fn new(rule: SettledRule) -> Self {
        assert!(rule.window > 0.0 && rule.latest > 2.0 * rule.window, "{rule:?}");
        Self { rule, samples: Default::default() }
    }

    /// Adds the sample at `at` flow-throughs. `asymmetry` is relative, like the tolerance.
    pub fn push(&mut self, at: f64, values: [f64; N], asymmetry: f64) -> Settled {
        let SettledRule { window, tolerance, growth, earliest, latest } = self.rule;
        self.samples.push_back(Sample { at, values, asymmetry });
        while self.samples.front().is_some_and(|s| s.at <= at - 2.0 * window) {
            self.samples.pop_front();
        }
        let peak = |from: f64, to: f64| {
            let inside = self.samples.iter().filter(|s| s.at > from && s.at <= to);
            largest(inside.map(|s| s.asymmetry))
        };
        let (before, now) = (peak(at - 2.0 * window, at - window), peak(at - window, at));
        let factor = now / before;
        let known = before.is_finite() && now.is_finite();
        let matters = !known
            || now > growth * before
                && !(now * factor.powf((latest - at) / window) <= tolerance);
        let full = at >= earliest.max(2.0 * window);
        if full && !matters && self.spread().iter().all(|s| *s <= tolerance) {
            Settled::Yes
        } else if at >= latest {
            Settled::Never
        } else {
            Settled::NotYet
        }
    }

    /// The spread of each value over the last window, relative to its mean.
    pub fn spread(&self) -> [f64; N] {
        let end = self.samples.back().map_or(0.0, |s| s.at);
        let last: Vec<_> = self.samples.iter().filter(|s| s.at > end - self.rule.window).collect();
        if last.len() < 3 {
            return [f64::INFINITY; N];
        }
        std::array::from_fn(|k| {
            let v = || last.iter().map(|s| s.values[k]);
            if v().any(|x| !x.is_finite()) {
                return f64::INFINITY;
            }
            let (lo, hi) = (v().fold(f64::INFINITY, f64::min), v().fold(f64::NEG_INFINITY, f64::max));
            (hi - lo) / (v().sum::<f64>() / last.len() as f64).abs()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Samples `f(t) = (value, asymmetry)` every 0.2 flow-throughs; the verdict and its time.
    fn run(f: impl Fn(f64) -> (f64, f64)) -> (Settled, f64) {
        let mut test = SettledTest::<1>::new(SettledRule::default());
        for n in 1.. {
            let t = 0.2 * f64::from(n);
            let (value, asymmetry) = f(t);
            let verdict = test.push(t, [value], asymmetry);
            if verdict != Settled::NotYet {
                return (verdict, t);
            }
        }
        unreachable!()
    }

    #[test]
    fn a_decaying_start_up_settles() {
        let (verdict, t) = run(|t| (1.0 + 0.5 * (-t / 3.0).exp(), 1.0e-16));
        assert_eq!(verdict, Settled::Yes);
        assert!((15.0..25.0).contains(&t), "settled at {t}");
    }

    #[test]
    fn the_crest_of_a_slow_swing_is_not_settled() {
        let swing = |t: f64| 1.0 + 0.3 * (std::f64::consts::TAU * t / 8.0).cos();
        assert_eq!(run(|t| (swing(t), 1.0e-16)).0, Settled::Never);
    }

    /// The plateau of a symmetric flow whose asymmetry grows 10-fold per window and then
    /// moves the value by 6 %.
    #[test]
    fn a_plateau_with_a_growing_asymmetry_is_not_settled() {
        let asymmetry = |t: f64| (1.0e-13 * 10f64.powf(t / 5.0)).min(0.02);
        let value = |t: f64| if asymmetry(t) < 0.02 { 1.06 } else { 1.0 };
        let (verdict, t) = run(|t| (value(t), asymmetry(t)));
        assert_eq!(verdict, Settled::Yes);
        assert!(t > 56.0, "stopped on the plateau at {t}");
    }

    /// The same with an asymmetry that grows only 1.4-fold per window.
    #[test]
    fn a_slowly_growing_asymmetry_is_not_settled() {
        let asymmetry = |t: f64| (2.0e-4 * 1.4f64.powf(t / 5.0)).min(0.02);
        let value = |t: f64| if asymmetry(t) < 0.02 { 1.06 } else { 1.0 };
        let (verdict, t) = run(|t| (value(t), asymmetry(t)));
        assert_eq!(verdict, Settled::Yes);
        assert!(t > 68.0, "stopped on the plateau at {t}");
    }

    #[test]
    fn noise_in_a_symmetric_flow_does_not_matter() {
        let noise = |t: f64| 1.0e-16 * (1.0 + 2.0 * (7.0 * t).sin().abs() + 0.02 * t);
        assert_eq!(run(|t| (1.0, noise(t))), (Settled::Yes, 10.0));
    }

    #[test]
    fn a_missing_value_is_not_settled() {
        assert_eq!(run(|_| (f64::NAN, 0.0)).0, Settled::Never);
    }

    #[test]
    fn a_missing_asymmetry_is_not_settled() {
        for missing in [f64::NAN, f64::INFINITY] {
            assert_eq!(run(|_| (1.0, missing)).0, Settled::Never, "always {missing}");
        }
        let once = |t: f64| if (4.9..5.1).contains(&t) { f64::NAN } else { 0.0 };
        assert_eq!(run(|t| (1.0, once(t))).0, Settled::Yes);
        assert!(run(|t| (1.0, once(t))).1 > 14.0, "the gap must leave both windows first");
    }

    #[test]
    fn the_largest_value_does_not_hide_a_missing_one() {
        assert_eq!(largest([1.0, 3.0, 2.0]), 3.0);
        assert_eq!(largest([]), 0.0);
        assert!(largest([1.0, f64::NAN, 2.0]).is_nan());
    }
}
