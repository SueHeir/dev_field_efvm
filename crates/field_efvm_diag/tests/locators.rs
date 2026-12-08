//! Unit tests for the locators, against fields whose answer is known exactly.
//!
//! Every tolerance in here is a *pin*, not a wish: it is the measured behaviour
//! of the locator, written down so a change to the locator has to argue with it.
//! Where a pin is loose the comment says why it has to be.

use field_efvm_diag::{
    budget_from_position_noise, detect_features, fit_even_parabola, locate_front,
    measure_front_noise, measure_subcell_noise, nose_protrusion, scan_front, tolerance_above_noise,
    Front, FrontProbeGeometry, FrontRule, ProbeProfile, ProbeShape, Row, ScaleJumpRule,
    SearchWindow,
};

const N: usize = 128;

fn grid(n: usize, dx: f64) -> Vec<f64> {
    (0..n).map(|i| i as f64 * dx).collect()
}

fn sampled(profile: &ProbeProfile, xs: &[f64], x0: f64, dx: f64) -> Vec<f64> {
    xs.iter().map(|&x| profile.at(x, x0, dx)).collect()
}

// ─── GradientMax: sub-cell accuracy on analytic fronts ──────────────────────

/// A `tanh` front two cells wide has a single genuine gradient maximum, and the
/// parabolic refinement is supposed to find it to a small fraction of a cell.
/// This pins the number it actually achieves.
#[test]
fn gradient_max_subcell_accuracy_on_tanh() {
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let noise = measure_subcell_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, N, 64);
    assert_eq!(noise.no_front, 0, "a resolved tanh front must be found at every phase");
    // Measured 2026-12-05, x86_64: max 0.02161, rms 0.01549, ptp 0.04322 cells.
    assert!(
        noise.max_abs_cells < 0.03,
        "tanh(w=2) sub-cell error {} cells is larger than the pinned 0.03",
        noise.max_abs_cells
    );
    assert!(
        noise.max_abs_cells > 0.01,
        "tanh(w=2) sub-cell error {} cells is SMALLER than the pin: the locator \
         got better, which is good news that must be re-pinned rather than \
         silently absorbed",
        noise.max_abs_cells
    );
    // The error is a quantisation, not an offset: it averages out over phase.
    assert!(noise.mean_bias_cells.abs() < 0.2 * noise.max_abs_cells);
}

/// Wider fronts are better resolved, so the sub-cell error must fall with width
/// once the front is resolved at all. This is the property that makes the
/// refinement worth having.
///
/// It holds from `w = 2` upward, and **not** below: measured 2026-12-05, the
/// error is 0.0093 at `w = 0.5`, 0.0354 at `w = 1`, 0.0216 at `w = 2`. A front
/// narrower than the central-difference stencil is a different regime — the
/// stencil straddles it whatever the phase, so the parabola is fitted to a
/// three-point triangle whose vertex happens to be a good estimate again. Pinned
/// as a range rather than a trend so that accident is on the record instead of
/// being mistaken for accuracy.
#[test]
fn gradient_max_error_falls_with_front_width_once_resolved() {
    let rule = FrontRule::GradientMax { g_min: 0.0 };
    let mut last = f64::INFINITY;
    for w in [2.0_f64, 4.0, 8.0] {
        let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: w });
        let e = measure_subcell_noise(&rule, &p, N, 64).max_abs_cells;
        assert!(e < last, "w = {w}: error {e} did not fall below the previous {last}");
        last = e;
    }
    // At w = 8 cells the front is very well resolved. Measured 0.00195.
    assert!(last < 3e-3, "w = 8 error {last} is worse than the pinned 3e-3");
    // Under-resolved fronts are NOT monotone, and are no worse than ~0.04.
    for w in [0.5_f64, 1.0] {
        let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: w });
        let e = measure_subcell_noise(&rule, &p, N, 64).max_abs_cells;
        assert!(e < 0.05, "w = {w}: error {e} exceeds the pinned 0.05");
    }
}

/// A sharp step is the one case the parabolic refinement **cannot** help with:
/// the gradient stencil sees a two-cell-wide triangle whose vertex estimate has
/// no sub-cell information in it. The locator must not pretend otherwise, and
/// this test pins how bad it is so nobody quotes a sub-cell band on a
/// first-order capture.
#[test]
fn gradient_max_on_an_exact_step_is_cell_level() {
    let p = ProbeProfile::unit(ProbeShape::Step);
    let noise = measure_subcell_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, N, 64);
    assert_eq!(noise.no_front, 0);
    // Measured 2026-12-05: max 0.50000, rms 0.28875, ptp 0.98438 cells — a full
    // cell of quantisation, which is what "no sub-cell information" looks like.
    assert!(
        noise.max_abs_cells > 0.4,
        "an exact step should NOT be locatable to better than about half a cell; \
         got {} cells, which means the probe or the rule changed",
        noise.max_abs_cells
    );
    assert!(noise.max_abs_cells <= 0.5 + 1e-12);
    assert!(noise.ptp_cells > 0.9);
}

/// A linear ramp has a **constant** interior gradient, so `GradientMax`'s argmax
/// is degenerate on it: every cell of a plateau `w − 2` cells wide carries the
/// same gradient to within floating-point round-off, and which one wins is
/// decided by that round-off. The parabolic step then sees
/// `g_{i−1} < g_i = g_{i+1}`, which puts the unclamped vertex at `+∞` and the
/// clamped one at exactly `+½` cell — nowhere near the plateau's centre.
///
/// The consequence, measured 2026-12-05 over `w = 4 … 16`, is a worst-case error
/// of `(w − 3)/2` cells: 0.50 at `w = 4`, 1.50 at `w = 6`, 2.50 at `w = 8`,
/// 6.50 at `w = 16`. The *mean* is not pinned, because it is round-off
/// (−0.008, −0.102, −2.008, −6.008 at those widths — erratic by construction);
/// the worst case is what a band has to survive.
///
/// This is the rule's real failure mode on a smeared, diffusive capture, and the
/// reason `GradientMax` is documented for distances on *resolved* fronts rather
/// than as a general-purpose locator. A front more than about four cells wide
/// needs a different rule, or the position it reports is not a position.
#[test]
fn gradient_max_on_a_wide_ramp_errs_by_half_the_plateau() {
    let rule = FrontRule::GradientMax { g_min: 0.0 };
    for w in [4.0_f64, 6.0, 8.0, 12.0, 16.0] {
        let p = ProbeProfile::unit(ProbeShape::Ramp { width_cells: w });
        let noise = measure_subcell_noise(&rule, &p, N, 64);
        assert_eq!(noise.no_front, 0);
        let expect = (w - 3.0) / 2.0;
        assert!(
            (noise.max_abs_cells - expect).abs() < 0.05,
            "ramp w = {w}: worst error {} cells is not the expected (w-3)/2 = {expect}",
            noise.max_abs_cells
        );
    }
    // And it is NOT sub-cell anywhere in that range, which is the point.
    for w in [4.0_f64, 6.0, 8.0] {
        let p = ProbeProfile::unit(ProbeShape::Ramp { width_cells: w });
        assert!(measure_subcell_noise(&rule, &p, N, 64).max_abs_cells >= 0.5 - 1e-12);
    }
}

/// A narrow ramp (2 cells) does have a usable gradient peak. Pinned separately
/// from the wide case so the boundary between "works" and "degenerate" is
/// recorded.
#[test]
fn gradient_max_subcell_accuracy_on_narrow_ramp() {
    let p = ProbeProfile::unit(ProbeShape::Ramp { width_cells: 2.0 });
    let noise = measure_subcell_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, N, 64);
    assert_eq!(noise.no_front, 0);
    // Measured 2026-12-05: max 0.08576, ptp 0.17153 cells — four times the
    // tanh(w=2) error, which is the price of the degenerate argmax even at the
    // width where the clamp recentres it.
    assert!(
        noise.max_abs_cells < 0.1,
        "narrow-ramp error {} cells exceeds the pinned 0.1",
        noise.max_abs_cells
    );
    assert!(noise.max_abs_cells > 0.05);
    // A one-cell ramp is a two-point stencil straddle: exactly recovered.
    let p1 = ProbeProfile::unit(ProbeShape::Ramp { width_cells: 1.0 });
    let n1 = measure_subcell_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p1, N, 64);
    assert!(n1.max_abs_cells < 1e-12, "ramp w=1 error {} is not exact", n1.max_abs_cells);
}

// ─── HalfJumpCrossing: cell-level by construction ───────────────────────────

/// The carbuncle rule reports cell centres, so its error is exactly the sub-cell
/// phase: uniform on `[-1, 0]` cells for a front that is detected on the first
/// cell at or past it. Pinned so that nobody adds a sub-cell refinement to it
/// without reading `front.rs`'s module docs about why it does not have one.
#[test]
fn half_jump_crossing_is_cell_quantised() {
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let rule = FrontRule::HalfJumpCrossing { trigger: p.half_jump_level() };
    let noise = measure_subcell_noise(&rule, &p, N, 64);
    assert_eq!(noise.no_front, 0);
    assert!(
        noise.ptp_cells > 0.9 && noise.ptp_cells <= 1.0 + 1e-12,
        "cell quantisation should span very nearly one cell; got {}",
        noise.ptp_cells
    );
    assert!(noise.max_abs_cells <= 1.0 + 1e-12);
    // And it is biased DOWNSTREAM by half a cell: the rule reports the first
    // cell at or past the trigger. Measured +0.49219. That bias is common-mode
    // across rows, which is exactly why a half-cell-quantised locator can still
    // support a one-cell protrusion band — the bias cancels in the difference,
    // the quantisation does not.
    assert!(
        (noise.mean_bias_cells - 0.5).abs() < 0.02,
        "half-jump bias {} is not the expected +0.5 cell",
        noise.mean_bias_cells
    );
}

/// The trigger level is what makes this rule monotone: a front that never
/// reaches it is not a weak front, it is no front.
#[test]
fn half_jump_crossing_respects_the_trigger() {
    let dx = 1.0;
    let xs = grid(N, dx);
    let p = ProbeProfile { shape: ProbeShape::Tanh { width_cells: 2.0 }, lo: 1.0, hi: 2.0 };
    let f = sampled(&p, &xs, 64.0, dx);
    // Trigger above the downstream state: nothing qualifies.
    let hit = locate_front(
        Row::new(&xs, &f, dx),
        &SearchWindow::unbounded(),
        &FrontRule::HalfJumpCrossing { trigger: 3.0 },
    );
    assert!(hit.is_none(), "a trigger above the post-shock state must find no front");
}

// ─── No front on a smooth field ─────────────────────────────────────────────

/// The headline safety property, and the one `GradientMax` needs most: on a
/// smooth field there is still a largest gradient, and the locator must report
/// **no front** rather than that gradient's position.
#[test]
fn gradient_max_reports_no_front_on_a_smooth_field() {
    let dx = 0.01;
    let xs = grid(N, dx);
    // A gentle cosine hump: smooth, strictly bounded gradient, no discontinuity.
    // max |df/dx| = A k = 0.1 * (2 pi / (N dx)) ~= 0.49 field units per length.
    let a = 0.1;
    let k = std::f64::consts::TAU / (N as f64 * dx);
    let f: Vec<f64> = xs.iter().map(|&x| 1.0 + a * (k * x).cos()).collect();
    let g_max_true = a * k;

    // A floor above the field's own largest gradient: no front.
    let hit = locate_front(
        Row::new(&xs, &f, dx),
        &SearchWindow::unbounded(),
        &FrontRule::GradientMax { g_min: 2.0 * g_max_true },
    );
    assert!(
        hit.is_none(),
        "smooth field: g_min above the true peak gradient must give None, got {hit:?}"
    );

    // And with no floor at all it DOES report a position — which is exactly the
    // failure mode `g_min` exists to prevent. Pinned so the danger stays visible
    // in the test suite rather than only in the docs.
    let unguarded = locate_front(
        Row::new(&xs, &f, dx),
        &SearchWindow::unbounded(),
        &FrontRule::GradientMax { g_min: 0.0 },
    );
    assert!(
        unguarded.is_some(),
        "with g_min = 0 the rule reports the largest wiggle; if that changed, the \
         docs in front.rs need changing too"
    );
}

/// A NaN in the field must fail the floor and give "no front", not propagate a
/// NaN position into a gate. This is why the `g_min` comparison in `front.rs` is
/// written as a negated `>=`.
#[test]
fn a_nan_peak_is_no_front_not_a_nan_position() {
    let dx = 1.0;
    let mut xs = grid(N, dx);
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let mut f = sampled(&p, &xs, 64.0, dx);
    f[30] = f64::NAN;
    let hit = locate_front(
        Row::new(&xs, &f, dx),
        &SearchWindow::unbounded(),
        &FrontRule::GradientMax { g_min: 0.01 },
    );
    // The NaN cell is skipped, so the real front is still found.
    assert!(hit.is_some_and(|h| h.x.is_finite()), "a single NaN cell must not poison the row");
    // An all-NaN row has no front.
    xs.truncate(N);
    let all_nan = vec![f64::NAN; N];
    assert!(locate_front(
        Row::new(&xs, &all_nan, dx),
        &SearchWindow::unbounded(),
        &FrontRule::GradientMax { g_min: 0.0 }
    )
    .is_none());
}

/// `HalfJumpCrossing` on a smooth field below the trigger: no front. Same
/// property, the other rule.
#[test]
fn half_jump_crossing_reports_no_front_on_a_smooth_field() {
    let dx = 0.01;
    let xs = grid(N, dx);
    let f: Vec<f64> = xs.iter().map(|&x| 1.0 + 0.1 * (x / (N as f64 * dx)).sin()).collect();
    assert!(locate_front(
        Row::new(&xs, &f, dx),
        &SearchWindow::unbounded(),
        &FrontRule::HalfJumpCrossing { trigger: 1.5 }
    )
    .is_none());
}

// ─── Search window ─────────────────────────────────────────────────────────

/// Two fronts on one row: the window must pick the upstream one, which is the
/// whole reason `bench_billig_standoff` has a shoulder cut.
#[test]
fn the_window_excludes_the_downstream_front() {
    let dx = 0.05;
    let radius = 1.0;
    // A domain from -4R to 0, cell centred, as the Billig case uses.
    let n = 80;
    let xs: Vec<f64> = (0..n).map(|i| -4.0 + (i as f64 + 0.5) * dx).collect();
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    // Bow shock at -1.5R; a stronger "shoulder" gradient at -0.1R.
    let mut f: Vec<f64> = xs.iter().map(|&x| p.at(x, -1.5, dx)).collect();
    for (i, &x) in xs.iter().enumerate() {
        if x > -0.2 {
            f[i] += 10.0 * (x + 0.2) / dx; // a much stronger gradient, downstream
        }
    }
    let rule = FrontRule::GradientMax { g_min: 0.0 };
    // Unbounded: the shoulder wins, which is the wrong answer.
    let wrong = locate_front(Row::new(&xs, &f, dx), &SearchWindow::unbounded(), &rule).unwrap();
    assert!(wrong.x > -0.5, "without a window the strongest gradient is the shoulder");
    // Billig's window on the stagnation row: the bow shock wins.
    let right =
        locate_front(Row::new(&xs, &f, dx), &SearchWindow::billig_blunt_body(0.0, radius, dx), &rule)
            .unwrap();
    assert!(
        (right.x + 1.5).abs() < 0.1 * dx,
        "windowed locator should find the bow shock at -1.5R, got {}",
        right.x
    );
}

/// Inside the body shadow the window must stop short of the surface; outside it,
/// at the shoulder cut.
#[test]
fn the_window_tracks_the_body_shadow() {
    let dx = 0.05;
    let r = 1.0;
    // On the axis the surface is at x = -R, and the window stops 1.5 cells
    // upstream of it.
    let w0 = SearchWindow::billig_blunt_body(0.0, r, dx);
    assert!((w0.x_max - (-1.0 - 1.5 * dx)).abs() < 1e-12);
    // At y = 0.6R the surface is at -0.8R, so the cut is -0.8R - 1.5 dx.
    let w1 = SearchWindow::billig_blunt_body(0.6, r, dx);
    assert!((w1.x_max - (-(1.0 - 0.36f64).sqrt() - 1.5 * dx)).abs() < 1e-12);
    // Well outside the shadow the shoulder cut at -0.25R takes over.
    let w2 = SearchWindow::billig_blunt_body(2.0, r, dx);
    assert!((w2.x_max - (-0.25)).abs() < 1e-12);
}

/// `HalfJumpCrossing` must report no front for a row whose scan reaches the body
/// before the trigger: the shock never got there.
#[test]
fn a_solid_mask_stops_the_half_jump_scan() {
    let dx = 1.0;
    let xs = grid(32, dx);
    let f = vec![1.0; 32]; // never reaches the trigger
    let mut solid = vec![false; 32];
    solid[16] = true;
    let hit = locate_front(
        Row::new(&xs, &f, dx).with_solid(&solid),
        &SearchWindow::unbounded(),
        &FrontRule::HalfJumpCrossing { trigger: 1.5 },
    );
    assert!(hit.is_none());
}

// ─── 1-D feature detection ─────────────────────────────────────────────────

/// Three features on one line, at known positions: a contact (small jump), a
/// shock (large jump) and a second contact of the opposite sign. The detector
/// must find exactly three, in order, with the right signs, and place each one
/// within a fraction of a cell.
#[test]
fn detect_features_finds_three_known_discontinuities() {
    let n = 1000;
    let dx = 1.0 / n as f64;
    let xs: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) * dx).collect();
    // rho: 1.0 | 2.0 (x>0.25) | 5.0 (x>0.5) | 3.0 (x>0.75)
    let f: Vec<f64> = xs
        .iter()
        .map(|&x| {
            if x < 0.25 {
                1.0
            } else if x < 0.5 {
                2.0
            } else if x < 0.75 {
                5.0
            } else {
                3.0
            }
        })
        .collect();
    let rule = ScaleJumpRule::new(0.008, 0.25, 0.35);
    let feats = detect_features(&xs, &f, &rule);
    assert_eq!(feats.len(), 3, "got {:?}", feats.iter().map(|q| q.x).collect::<Vec<_>>());
    let want = [0.25, 0.5, 0.75];
    let signs = [1.0, 1.0, -1.0];
    for (k, q) in feats.iter().enumerate() {
        assert!(
            (q.x - want[k]).abs() < dx,
            "feature {k} at {} is more than one cell from {}",
            q.x,
            want[k]
        );
        assert!(q.jump * signs[k] > 0.0, "feature {k} jump sign is wrong: {}", q.jump);
    }
    // Left/right states are the medians either side, so they are the exact
    // plateau values on a piecewise-constant field.
    assert!((feats[1].left - 2.0).abs() < 1e-12);
    assert!((feats[1].right - 5.0).abs() < 1e-12);
}

/// The whole point of specifying `w` in physical length: the same features, the
/// same positions, at four resolutions. This is what "resolution-independent"
/// has to mean to be worth saying.
#[test]
fn detect_features_is_resolution_independent() {
    let rule = ScaleJumpRule::new(0.008, 0.25, 0.35);
    let mut positions: Vec<Vec<f64>> = vec![];
    for n in [400usize, 800, 1600, 3200] {
        let dx = 1.0 / n as f64;
        let xs: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) * dx).collect();
        let f: Vec<f64> = xs.iter().map(|&x| if x < 0.4 { 1.0 } else { 4.0 }).collect();
        let feats = detect_features(&xs, &f, &rule);
        assert_eq!(feats.len(), 1, "n = {n}: expected one feature, got {}", feats.len());
        positions.push(vec![feats[0].x]);
        assert!(
            (feats[0].x - 0.4).abs() < 2.0 * dx,
            "n = {n}: feature at {} is more than two cells from 0.4",
            feats[0].x
        );
    }
    // And the answers agree with each other to well inside the coarsest cell.
    let spread = positions
        .iter()
        .flatten()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
    assert!(spread.1 - spread.0 < 1.0 / 400.0, "positions spread by {:?}", spread);
}

/// A smooth field has no discontinuities, and the detector must say so. Both
/// floors are tested: a jump too small in absolute terms, and one too small
/// relative to the state either side.
#[test]
fn detect_features_finds_nothing_on_a_smooth_field() {
    let n = 1000;
    let dx = 1.0 / n as f64;
    let xs: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) * dx).collect();
    let rule = ScaleJumpRule::new(0.008, 0.25, 0.35);

    // A smooth sinusoid of amplitude 1 about 1: gradients are gentle, so no
    // scale-w jump reaches j_min = 0.25 over w = 8 cells.
    let smooth: Vec<f64> =
        xs.iter().map(|&x| 1.0 + (std::f64::consts::TAU * x).sin()).collect();
    assert!(detect_features(&xs, &smooth, &rule).is_empty());

    // A jump of 0.3 on a base of 100: passes j_min, fails s_min (0.003 < 0.35).
    let tiny_relative: Vec<f64> =
        xs.iter().map(|&x| if x < 0.5 { 100.0 } else { 100.3 }).collect();
    assert!(detect_features(&xs, &tiny_relative, &rule).is_empty());

    // A jump of 0.1 on a base of 1: fails j_min (0.1 < 0.25) and fails s_min
    // (0.1/1.1 < 0.35) too. Both floors agree there is nothing here.
    let tiny_absolute: Vec<f64> = xs.iter().map(|&x| if x < 0.5 { 1.0 } else { 1.1 }).collect();
    assert!(detect_features(&xs, &tiny_absolute, &rule).is_empty());
}

#[test]
fn median_handles_both_parities_and_the_empty_slice() {
    assert_eq!(field_efvm_diag::median(&[3.0, 1.0, 2.0]), 2.0);
    assert_eq!(field_efvm_diag::median(&[4.0, 1.0, 3.0, 2.0]), 2.5);
    assert!(field_efvm_diag::median(&[]).is_nan());
}

// ─── Parabola fit and protrusion ───────────────────────────────────────────

#[test]
fn fit_even_parabola_recovers_an_exact_parabola() {
    let pts: Vec<(f64, f64)> =
        (-20..=20).map(|k| k as f64 * 0.05).map(|y| (y, -1.5 + 0.4 * y * y)).collect();
    let fit = fit_even_parabola(&pts);
    assert!((fit.a + 1.5).abs() < 1e-12, "a = {}", fit.a);
    assert!((fit.b - 0.4).abs() < 1e-12, "b = {}", fit.b);
    assert!((fit.nose_radius() - 1.25).abs() < 1e-12);
}

#[test]
fn fit_even_parabola_degenerates_to_a_flat_front() {
    // All samples at the same |y|: y² is constant, the fit is underdetermined,
    // and the least committal answer is a flat front at the mean x.
    let pts = [(-0.5, 1.0), (0.5, 3.0)];
    let fit = fit_even_parabola(&pts);
    assert_eq!(fit.b, 0.0);
    assert!((fit.a - 2.0).abs() < 1e-12);
}

/// The protrusion metric on a front that is exactly the parabola it is fitted
/// against: zero, to round-off. That is the null result the carbuncle gate needs
/// in order for a non-zero reading to mean anything.
#[test]
fn nose_protrusion_is_zero_on_a_smooth_parabolic_front() {
    let dx = 0.025;
    let radius = 0.5;
    let n = 81;
    let mut front = Front::default();
    for j in 0..n {
        let y = -1.0 + j as f64 * dx;
        front.y.push(y);
        front.x.push(Some(-0.8 + 0.6 * y * y));
    }
    let p = nose_protrusion(&front, 0.0, radius, dx, 0.3, 1.0);
    assert!(p.n_fit > 10 && p.n_nose > 5, "bands: fit {} nose {}", p.n_fit, p.n_nose);
    assert!(p.cells.abs() < 1e-10, "protrusion on a smooth parabola is {} cells", p.cells);
}

/// A one-cell upstream bulge on the stagnation row is exactly one cell of
/// protrusion. The fit must not absorb it — which is why the fit band excludes
/// the nose.
#[test]
fn nose_protrusion_measures_a_planted_carbuncle() {
    let dx = 0.025;
    let radius = 0.5;
    let n = 81;
    let mut front = Front::default();
    let mut j_mid = 0;
    for j in 0..n {
        let y = -1.0 + j as f64 * dx;
        front.y.push(y);
        front.x.push(Some(-0.8 + 0.6 * y * y));
        if y.abs() < 0.5 * dx {
            j_mid = j;
        }
    }
    // Push the nose row one cell upstream (toward -x).
    front.x[j_mid] = Some(front.x[j_mid].unwrap() - dx);
    let p = nose_protrusion(&front, 0.0, radius, dx, 0.3, 1.0);
    assert!(
        (p.cells - 1.0).abs() < 1e-9,
        "a one-cell bulge must read as 1.000 cells, got {}",
        p.cells
    );
    assert!(p.at_y.abs() < 0.5 * dx);
}

/// No front under the nose is a failure, not a pass.
#[test]
fn nose_protrusion_is_infinite_with_no_nose_front() {
    let dx = 0.025;
    let mut front = Front::default();
    for j in 0..81 {
        let y = -1.0 + j as f64 * dx;
        front.y.push(y);
        // Nothing inside |y| < 0.15 (= 0.3 * 0.5).
        front.x.push(if y.abs() < 0.15 { None } else { Some(-0.8 + 0.6 * y * y) });
    }
    let p = nose_protrusion(&front, 0.0, 0.5, dx, 0.3, 1.0);
    assert!(p.cells.is_infinite() && p.cells > 0.0);
    assert_eq!(p.n_nose, 0);
}

// ─── Front diagnostics ─────────────────────────────────────────────────────

#[test]
fn roughness_and_asymmetry_are_zero_on_a_straight_symmetric_front() {
    let dx = 0.05;
    let mut front = Front::default();
    for j in 0..40 {
        let y = -1.0 + (j as f64 + 0.5) * dx;
        front.y.push(y);
        front.x.push(Some(-1.5));
    }
    assert_eq!(front.roughness_cells(dx, 0.0, 1.0), 0.0);
    assert_eq!(front.asymmetry_cells(dx, 0.0), 0.0);
    assert_eq!(front.found(), 40);
}

#[test]
fn roughness_sees_a_single_displaced_row() {
    let dx = 0.05;
    let mut front = Front::default();
    for j in 0..41 {
        front.y.push(-1.0 + j as f64 * dx);
        front.x.push(Some(-1.5));
    }
    front.x[20] = Some(-1.5 - 0.3 * dx);
    // Second difference of a single spike of height h is -2h, so 0.6 cells.
    assert!((front.roughness_cells(dx, 0.0, 1.0) - 0.6).abs() < 1e-12);
}

#[test]
fn scan_front_keeps_the_holes() {
    let dx = 1.0;
    let xs = grid(32, dx);
    let shocked: Vec<f64> = xs.iter().map(|&x| if x < 16.0 { 1.0 } else { 2.0 }).collect();
    let flat = vec![1.0; 32];
    let rows = vec![
        (0.0, Row::new(&xs, &shocked, dx), SearchWindow::unbounded()),
        (1.0, Row::new(&xs, &flat, dx), SearchWindow::unbounded()),
        (2.0, Row::new(&xs, &shocked, dx), SearchWindow::unbounded()),
    ];
    let front = scan_front(rows, &FrontRule::HalfJumpCrossing { trigger: 1.5 });
    assert_eq!(front.len(), 3);
    assert_eq!(front.found(), 2);
    assert!(front.x[1].is_none());
}

// ─── The noise floor, and the tolerance derived from it ────────────────────

/// The measurement this crate exists for: what does the Billig benchmark's own
/// `rough_cells` diagnostic read on a front that is *exactly* smooth?
///
/// Geometry is case `m6_r20_hllc_fo`: 20 cells per body radius, standoff
/// Δ/R = 0.553 (the measured value), Billig shock-curvature radius
/// R_c/R = 1.129 at M = 6, domain x ∈ [-4R, 0], y ∈ [-3R, 3R].
///
/// Measured 2026-12-05, x86_64, tanh front 2 cells wide:
/// position 0.02159 cells, roughness 0.10558, of which 0.04429 is the front's
/// own `Δx / R_c` curvature, so the locator's excess is 0.0613 cells.
/// With a *ramp* 2 cells wide — the honest stand-in for a first-order capture,
/// and `m6_r20_hllc_fo` is `hllc+fo` — the roughness floor is 0.29359 cells.
/// The case measured 0.465 against a 0.5 band. See the crate README.
#[test]
fn front_noise_floor_at_the_billig_m6_r20_geometry() {
    let geom = FrontProbeGeometry::billig(20, 0.553, 1.129, -4.0, 3.0);
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let b = measure_front_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, &geom);
    assert_eq!(b.rows_found, b.rows_total, "every row of the probe must find the front");
    // Per-row position error is sub-cell, as the refinement promises.
    assert!(b.position_cells < 0.03, "position noise {} cells", b.position_cells);
    // The roughness floor is NOT sub-cell: a second difference amplifies it.
    assert!(
        b.roughness_cells > 0.09 && b.roughness_cells < 0.13,
        "roughness floor {} cells is outside the pinned [0.09, 0.13]",
        b.roughness_cells
    );
    // The analytic part of the roughness is exactly dx/rc cells.
    let analytic = 1.0 / (20.0 * 1.129);
    assert!(
        (b.roughness_cells_exact - analytic).abs() < 1e-6,
        "exact-front roughness {} is not dx/rc = {}",
        b.roughness_cells_exact,
        analytic
    );
    // The locator's own excess obeys the analytic 4e bound.
    assert!(
        b.roughness_excess_cells() <= 4.0 * b.position_cells + 1e-12,
        "excess roughness {} exceeds the 4e bound {}",
        b.roughness_excess_cells(),
        4.0 * b.position_cells
    );
    // Exactly symmetric input on an exactly symmetric row grid: mirror rows sit
    // at the same sub-cell phase, so the asymmetry error cancels completely.
    // This is why bench_billig_standoff's asym band is sound and its roughness
    // band is not.
    assert!(
        b.asymmetry_cells < 1e-12,
        "a mirror-symmetric probe must give zero asymmetry to round-off, got {}",
        b.asymmetry_cells
    );
}

/// A first-order capture is a ramp, not a tanh, and the roughness floor for one
/// is nearly three times larger. This is the number that makes the Billig
/// benchmark's 0.5-cell roughness band indefensible for an `hllc+fo` case:
/// 0.294 cells of floor against a 0.5 band is a factor of 1.7, not the order of
/// magnitude the diagnostic is supposed to have.
#[test]
fn the_first_order_roughness_floor_is_most_of_the_billig_band() {
    let geom = FrontProbeGeometry::billig(20, 0.553, 1.129, -4.0, 3.0);
    let p = ProbeProfile::unit(ProbeShape::Ramp { width_cells: 2.0 });
    let b = measure_front_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, &geom);
    assert_eq!(b.rows_found, b.rows_total);
    assert!(
        b.roughness_cells > 0.25 && b.roughness_cells < 0.35,
        "first-order roughness floor {} cells is outside the pinned [0.25, 0.35]",
        b.roughness_cells
    );
    // The band bench_billig_standoff gates at.
    let band = 0.5;
    assert!(
        band < 3.0 * b.roughness_cells,
        "if this ever passes, the band really is an order of magnitude above the \
         floor and the README's finding is stale"
    );
    // What a 10x-above-noise band would have to be.
    assert!(tolerance_above_noise(b.roughness_cells, 10.0) > 2.5);
}

/// The analytic propagation bounds the measured **excess**, in the direction the
/// docs claim. It does not bound `roughness_cells` itself, which also contains
/// the front's real curvature — the distinction the first version of this crate
/// got wrong and this test exists to keep straight.
#[test]
fn the_analytic_bound_bounds_the_measured_excess() {
    let geom = FrontProbeGeometry::billig(20, 0.553, 1.129, -4.0, 3.0);
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let b = measure_front_noise(&FrontRule::GradientMax { g_min: 0.0 }, &p, &geom);
    let bound = budget_from_position_noise(b.position_cells);
    assert!(bound.roughness_cells >= b.roughness_excess_cells() - 1e-12);
    assert!(bound.asymmetry_cells >= b.asymmetry_cells - 1e-12);
    // And the bound is loose, because adjacent rows' errors are correlated.
    assert!(bound.roughness_cells > 1.2 * b.roughness_excess_cells());
}

/// Refinement buys you the **geometric** part of the roughness and nothing else:
/// `roughness_cells_exact` falls like `Δx / R_c`, while the locator's excess is a
/// fixed fraction of a cell at every resolution and if anything creeps up.
///
/// This is the result that kills "just run it finer" as an answer to a tight
/// roughness band, and it is why the band has to be derived from a measured
/// floor rather than from a round number.
#[test]
fn refinement_buys_the_geometric_roughness_and_not_the_locator_noise() {
    let p = ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 });
    let rule = FrontRule::GradientMax { g_min: 0.0 };
    let mut last_exact = f64::INFINITY;
    let mut excess: Vec<f64> = vec![];
    for cpr in [10usize, 20, 40, 80] {
        let geom = FrontProbeGeometry::billig(cpr, 0.553, 1.129, -4.0, 3.0);
        let b = measure_front_noise(&rule, &p, &geom);
        // The geometric part halves with every refinement, exactly.
        assert!(
            b.roughness_cells_exact < 0.51 * last_exact,
            "cells/radius = {cpr}: exact roughness {} did not halve from {}",
            b.roughness_cells_exact,
            last_exact
        );
        last_exact = b.roughness_cells_exact;
        excess.push(b.roughness_excess_cells());
    }
    // The locator's excess does NOT fall. Measured 2026-12-05, cpr 10..80:
    // 0.1169, 0.0613, 0.0686, 0.0825 cells.
    let (lo, hi) = excess
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
    assert!(lo > 0.04, "excess roughness floor collapsed to {lo}: re-pin and re-read");
    assert!(hi < 0.15, "excess roughness floor {hi} is above the pinned 0.15");
    // Eight times the grid, and the floor is no better than at the coarsest.
    assert!(
        excess[3] > 0.5 * excess[0],
        "the excess fell by more than 2x over an 8x refinement; the claim that it \
         is resolution-independent needs restating"
    );
}
