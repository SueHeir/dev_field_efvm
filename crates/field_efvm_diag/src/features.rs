//! The 1-D, resolution-independent shock **and contact** locator.
//!
//! Harvested verbatim (behaviour, constants and all) from
//! `examples/bench_blast_waves/main.rs`, where it is the twin of
//! `reference/digitize_fig2h.py::detect` — the same rule applied to the solver's
//! density field and to the digitized published figure, which is the only thing
//! that makes the two sets of positions comparable. Do not "improve" it without
//! changing that script in the same commit: they are a matched pair.

/// One detected discontinuity on a 1-D profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Feature {
    /// Position: where the field crosses the midpoint of the median left and
    /// median right states. Sub-cell by linear interpolation.
    pub x: f64,
    /// Cell index of the discrete jump extremum the feature was found at.
    pub index: usize,
    /// Median of the field over `[i − 2w, i − w]`.
    pub left: f64,
    /// Median of the field over `[i + w, i + 2w]`.
    pub right: f64,
    /// `f(x + w) − f(x − w)` at the extremum. Its **sign** is the direction of
    /// the jump, which is how shocks and contacts are told apart in an ordered
    /// list of features.
    pub jump: f64,
}

/// The detection rule: a scale-`w` jump with an absolute **and** a relative
/// threshold.
///
/// `w` is set in *physical* length, not cells, and converted with the profile's
/// own `dx`. That is what makes the rule resolution-independent: the same
/// `w_phys` picks out the same physical feature at `N = 200` and at
/// `N = 12800`, where a fixed stencil width in cells would not.
///
/// * `j_min` — absolute floor on `|jump|`. Rejects ripples in a flat region.
/// * `s_min` — floor on `|jump| / max(|f(x−w)|, |f(x+w)|)`. Rejects a jump that
///   is large in absolute terms only because the state either side is large,
///   which is what keeps a strong rarefaction out of the list.
///
/// Both floors must be passed. Neither is a tunable knob per case: a locator
/// whose thresholds are fitted per scheme is not measuring the scheme.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScaleJumpRule {
    /// Half-width of the jump stencil, in the units of `xs`.
    pub w_phys: f64,
    /// Absolute floor on `|jump|`.
    pub j_min: f64,
    /// Relative floor on `|jump| / scale`.
    pub s_min: f64,
}

impl ScaleJumpRule {
    /// The rule as `bench_blast_waves/config.toml` `[detection]` declares it.
    pub const fn new(w_phys: f64, j_min: f64, s_min: f64) -> Self {
        Self { w_phys, j_min, s_min }
    }
}

/// Median of `v`, by value. `NaN` for an empty slice.
///
/// Used for the left and right states rather than the mean because one cell of
/// post-shock overshoot inside the averaging window would bias a mean and shift
/// the reported crossing; a median does not notice it.
pub fn median(v: &[f64]) -> f64 {
    let mut s: Vec<f64> = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if s.is_empty() {
        f64::NAN
    } else if s.len() % 2 == 1 {
        s[s.len() / 2]
    } else {
        0.5 * (s[s.len() / 2 - 1] + s[s.len() / 2])
    }
}

/// Every discontinuity on a 1-D cell-centred profile, in increasing `x`.
///
/// `xs` must be uniformly spaced and increasing; `dx` is taken as
/// `(xs[n−1] − xs[0]) / (n − 1)`.
///
/// The rule, in full:
///
/// 1. `jump(i) = f[i + w] − f[i − w]`, with `w = round(w_phys / dx)` cells,
///    at least 1.
/// 2. A candidate is an `i` where `|jump|` is a local maximum over `±w` cells
///    *and* `|jump| ≥ j_min` *and* `|jump| / max(|f[i−w]|, |f[i+w]|) ≥ s_min`.
/// 3. Candidates closer than `2w` are merged, keeping the strongest.
/// 4. The reported position is where `f` crosses
///    `½ (median f over [i−2w, i−w] + median f over [i+w, i+2w])`, found by
///    linear interpolation on the first bracketing cell pair within `±w`;
///    the cell centre `xs[i]` if nothing brackets it.
///
/// Returns an empty vector for a profile too short to carry the stencil, which
/// is the honest answer rather than a guess.
pub fn detect_features(xs: &[f64], f: &[f64], rule: &ScaleJumpRule) -> Vec<Feature> {
    let n = xs.len();
    if n < 8 || f.len() != n {
        return vec![];
    }
    let dx = (xs[n - 1] - xs[0]) / (n - 1) as f64;
    let w = ((rule.w_phys / dx).round() as usize).max(1);
    if n <= 2 * w + 2 {
        return vec![];
    }
    let jump = |i: usize| f[i + w] - f[i - w];
    let mut cand: Vec<usize> = Vec::new();
    for i in w..n - w {
        let j = jump(i);
        if j.abs() < rule.j_min {
            continue;
        }
        let scale = f[i - w].abs().max(f[i + w].abs());
        if scale <= 0.0 || j.abs() / scale < rule.s_min {
            continue;
        }
        let (lo, hi) = (i.saturating_sub(w).max(w), (i + w + 1).min(n - w));
        let local_max = (lo..hi).map(|k| jump(k).abs()).fold(0.0f64, f64::max);
        if j.abs() >= local_max - 1e-12 {
            cand.push(i);
        }
    }
    let mut kept: Vec<usize> = Vec::new();
    for i in cand {
        match kept.last().copied() {
            Some(last) if i - last < 2 * w => {
                if jump(i).abs() > jump(last).abs() {
                    *kept.last_mut().unwrap() = i;
                }
            }
            _ => kept.push(i),
        }
    }
    kept.into_iter()
        .map(|i| {
            let left = median(&f[i.saturating_sub(2 * w)..=i - w]);
            let right = median(&f[i + w..(i + 2 * w + 1).min(n)]);
            let half = 0.5 * (left + right);
            let mut x = xs[i];
            for k in i.saturating_sub(w)..(i + w).min(n - 1) {
                let (a, b) = (f[k], f[k + 1]);
                if (a - half) * (b - half) <= 0.0 && a != b {
                    x = xs[k] + (xs[k + 1] - xs[k]) * (half - a) / (b - a);
                    break;
                }
            }
            Feature { x, index: i, left, right, jump: jump(i) }
        })
        .collect()
}
