//! The **Taylor–Maccoll** reference solution for supersonic flow over a circular
//! cone, integrated here from the ODE rather than read off a chart.
//!
//! # Provenance
//!
//! The governing equation is Taylor & Maccoll's (G. I. Taylor and J. W. Maccoll,
//! *The Air Pressure on a Cone Moving at High Speeds*, Proc. Roy. Soc. London A
//! **139**(838):278–311, 1933, `doi:10.1098/rspa.1933.0017`). The form used
//! below, the shock-angle iteration, and the isentropic surface-pressure
//! recovery follow J. D. Anderson, *Modern Compressible Flow: With Historical
//! Perspective*, 3rd ed., McGraw-Hill 2003, §10.4 ("Cones at angle of attack" is
//! §10.5 and is **not** used — this is the zero-incidence case). The oblique
//! shock relations used for the post-shock initial condition are Anderson §4.3
//! (eqs. 4.9, 4.10, 4.11 for `p₂/p₁`, `ρ₂/ρ₁`, `M_{n2}`) and the θ–β–M relation
//! §4.4 (eq. 4.17). The tabulated solutions of this same ODE are Sims, *Tables
//! for Supersonic Flow around Right Circular Cones at Zero Angle of Attack*,
//! NASA SP-3004 (1964); that document is not in the local literature drop, so
//! this integration is checked against the ODE's own analytic limits and against
//! two textbook inequalities instead (see [`self_check`]).
//!
//! # The equations
//!
//! In spherical coordinates with the cone axis at `θ = 0`, conical flow depends
//! only on `θ`. The radial momentum equation gives `dV_r/dθ = V_θ` directly; the
//! θ-momentum equation plus continuity and isentropy give
//!
//! ```text
//! dV_θ/dθ = [ V_r V_θ² − a² (2 V_r + V_θ cot θ) ] / (a² − V_θ²)
//! a² = (γ−1)/2 · (V_max² − V_r² − V_θ²)
//! ```
//!
//! with `V_max² = 2 a₀²/(γ−1)` the (constant) maximum speed from the energy
//! equation. Everything here is non-dimensionalised by the **total** sound speed
//! `a₀ = 1`, so `V_max = √(2/(γ−1))` and all velocities are `O(1)`.
//!
//! # The procedure
//!
//! 1. Guess the shock angle `β`.
//! 2. Oblique-shock the free stream through `β`: get `M₂`, the deflection `δ`,
//!    and `p₂/p₁`.
//! 3. Set `V_r(β) = V₂ cos(β−δ)`, `V_θ(β) = −V₂ sin(β−δ)` and integrate the ODE
//!    *inward* (decreasing `θ`) with RK4 until `V_θ` changes sign. That `θ` is
//!    the cone half-angle the guessed `β` actually produces.
//! 4. Bisect on `β` for the requested half-angle, taking the **weak** (smallest
//!    `β`) root, which is the physical attached-shock solution.
//! 5. The flow behind a conical shock has uniform entropy (every streamline
//!    crosses the same shock strength), so the surface pressure follows from the
//!    post-shock stagnation pressure isentropically:
//!    `p/p₂ = [(1 + (γ−1)/2 M₂²)/(1 + (γ−1)/2 M²)]^{γ/(γ−1)}`.

#![allow(dead_code)]

/// One converged conical-flow solution.
#[derive(Clone, Debug)]
pub struct ConeSolution {
    /// Free-stream Mach number.
    pub m1: f64,
    /// Cone half-angle [rad].
    pub theta_c: f64,
    /// Shock angle from the axis [rad].
    pub beta: f64,
    /// Flow deflection immediately behind the shock [rad].
    pub delta: f64,
    /// Static pressure ratio across the conical shock.
    pub p2_over_p1: f64,
    /// Mach number immediately behind the shock.
    pub m2: f64,
    /// Mach number on the cone surface.
    pub m_wall: f64,
    /// Cone surface static pressure, over the free-stream static pressure.
    pub p_wall_over_p1: f64,
    /// Surface pressure coefficient `(p_w − p₁)/(½ γ p₁ M₁²)`.
    pub cp_wall: f64,
    /// `(θ, p/p₁, M)` samples from the shock inward to the cone surface, in
    /// **decreasing** `θ`. Used to compare a computed field cell by cell.
    pub profile: Vec<(f64, f64, f64)>,
}

impl ConeSolution {
    /// Interpolate `p/p₁` at polar angle `theta` (rad). Returns `None` outside
    /// `[θ_c, β]` — i.e. inside the cone or ahead of the shock.
    pub fn pressure_at(&self, theta: f64) -> Option<f64> {
        let pr = &self.profile;
        if theta > pr[0].0 || theta < pr[pr.len() - 1].0 {
            return None;
        }
        // profile is sorted by decreasing theta
        let mut lo = 0usize;
        let mut hi = pr.len() - 1;
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if pr[mid].0 >= theta {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (t0, p0, _) = pr[lo];
        let (t1, p1, _) = pr[hi];
        let w = if (t0 - t1).abs() < 1e-300 { 0.0 } else { (t0 - theta) / (t0 - t1) };
        Some(p0 + w * (p1 - p0))
    }
}

/// `V_max` for `a₀ = 1`.
fn v_max(gamma: f64) -> f64 {
    (2.0 / (gamma - 1.0)).sqrt()
}

#[inline]
fn sound_speed_sq(gamma: f64, vr: f64, vt: f64) -> f64 {
    0.5 * (gamma - 1.0) * (v_max(gamma) * v_max(gamma) - vr * vr - vt * vt)
}

/// `(dV_r/dθ, dV_θ/dθ)`.
#[inline]
fn rhs(gamma: f64, theta: f64, vr: f64, vt: f64) -> (f64, f64) {
    let a2 = sound_speed_sq(gamma, vr, vt);
    let cot = theta.cos() / theta.sin();
    let denom = a2 - vt * vt;
    let dvt = (vr * vt * vt - a2 * (2.0 * vr + vt * cot)) / denom;
    (vt, dvt)
}

/// Post-shock state for a given free-stream Mach number and shock angle.
/// `None` if the shock angle is below the Mach angle (no shock).
pub fn oblique_shock(m1: f64, beta: f64, gamma: f64) -> Option<(f64, f64, f64)> {
    let mn1 = m1 * beta.sin();
    if mn1 <= 1.0 + 1e-12 {
        return None;
    }
    let mn1sq = mn1 * mn1;
    let p2_p1 = (2.0 * gamma * mn1sq - (gamma - 1.0)) / (gamma + 1.0);
    let rho2_rho1 = ((gamma + 1.0) * mn1sq) / ((gamma - 1.0) * mn1sq + 2.0);
    let tan_delta = 2.0 / beta.tan() * (mn1sq - 1.0)
        / (m1 * m1 * (gamma + (2.0 * beta).cos()) + 2.0);
    let delta = tan_delta.atan();
    if !(delta > 0.0) || delta >= beta {
        return None;
    }
    let mn2sq = (1.0 + 0.5 * (gamma - 1.0) * mn1sq) / (gamma * mn1sq - 0.5 * (gamma - 1.0));
    let m2 = mn2sq.sqrt() / (beta - delta).sin();
    let _ = rho2_rho1;
    Some((p2_p1, m2, delta))
}

/// Integrate the ODE inward from the shock and return the cone half-angle it
/// produces, plus the `(θ, V_r, V_θ)` history. `None` if the integration runs
/// into the axis without `V_θ` reaching zero (no attached cone solution).
fn integrate_inward(
    m1: f64,
    beta: f64,
    gamma: f64,
    d_theta: f64,
) -> Option<(f64, Vec<(f64, f64, f64)>, f64, f64)> {
    let (p2_p1, m2, delta) = oblique_shock(m1, beta, gamma)?;
    // a₀ = 1 ⇒ a₁² = 1/(1 + (γ−1)/2 M₁²); a₂/a₁ from T₂/T₁ = (p₂/p₁)(ρ₁/ρ₂).
    let a1 = (1.0 / (1.0 + 0.5 * (gamma - 1.0) * m1 * m1)).sqrt();
    // V₂ from the isentropic energy relation with the *same* a₀ (total enthalpy
    // is conserved across a shock), which avoids needing ρ₂/ρ₁ at all:
    //   a₂² = (γ−1)/2 (V_max² − V₂²) and M₂ = V₂/a₂
    //   ⇒ V₂² = V_max² / (1 + 2/((γ−1) M₂²))
    let v2 = (v_max(gamma) * v_max(gamma) / (1.0 + 2.0 / ((gamma - 1.0) * m2 * m2))).sqrt();
    let _ = a1;

    let mut theta = beta;
    let mut vr = v2 * (beta - delta).cos();
    let mut vt = -v2 * (beta - delta).sin();
    let mut hist = vec![(theta, vr, vt)];
    let h = -d_theta;
    // Hard floor: do not integrate into the axis singularity.
    let theta_min = 1.0e-3;
    while theta + h > theta_min {
        let (k1r, k1t) = rhs(gamma, theta, vr, vt);
        let (k2r, k2t) = rhs(gamma, theta + 0.5 * h, vr + 0.5 * h * k1r, vt + 0.5 * h * k1t);
        let (k3r, k3t) = rhs(gamma, theta + 0.5 * h, vr + 0.5 * h * k2r, vt + 0.5 * h * k2t);
        let (k4r, k4t) = rhs(gamma, theta + h, vr + h * k3r, vt + h * k3t);
        let vr_n = vr + h / 6.0 * (k1r + 2.0 * k2r + 2.0 * k3r + k4r);
        let vt_n = vt + h / 6.0 * (k1t + 2.0 * k2t + 2.0 * k3t + k4t);
        let theta_n = theta + h;
        if !vr_n.is_finite() || !vt_n.is_finite() {
            return None;
        }
        if vt_n >= 0.0 {
            // V_θ crossed zero between theta and theta_n: that is the cone
            // surface. Linear interpolation in V_θ, then one Newton polish on
            // the interpolated point.
            let w = vt / (vt - vt_n);
            let theta_c = theta + w * h;
            let vr_c = vr + w * (vr_n - vr);
            hist.push((theta_c, vr_c, 0.0));
            return Some((theta_c, hist, p2_p1, m2));
        }
        theta = theta_n;
        vr = vr_n;
        vt = vt_n;
        hist.push((theta, vr, vt));
    }
    None
}

/// Solve the cone problem: find the weak-shock `β` giving the requested half-angle.
///
/// `d_theta` is the RK4 step in radians (default `1e-5` via [`solve_cone`]).
pub fn solve_cone_with_step(
    m1: f64,
    theta_c_target: f64,
    gamma: f64,
    d_theta: f64,
) -> Option<ConeSolution> {
    let mu = (1.0 / m1).asin(); // Mach angle: the theta_c -> 0 limit of beta
    // theta_c(beta) rises from 0 at beta = mu to a maximum (the detachment
    // angle) and then falls back to 0 at beta = 90 deg (a normal shock deflects
    // nothing). So the target has TWO roots and the weak, physical one is the
    // first. Seeding the scan with the analytic point (mu, 0) matters: without
    // it the first scan sample already overshoots the target for small
    // half-angles and the scan walks past the weak root to the strong one near
    // 90 deg, which is how this function first reported beta = 90 deg for a
    // 0.25-degree cone.
    let n_scan = 400;
    let beta_hi_scan = 0.5 * std::f64::consts::PI - 1e-6;
    let mut prev: Option<(f64, f64)> = Some((mu, 0.0));
    let mut bracket: Option<(f64, f64)> = None;
    for i in 1..=n_scan {
        let beta = mu + (beta_hi_scan - mu) * (i as f64 / n_scan as f64);
        let Some((tc, _, _, _)) = integrate_inward(m1, beta, gamma, d_theta) else {
            continue;
        };
        if let Some((bp, tp)) = prev {
            if (tp - theta_c_target) * (tc - theta_c_target) <= 0.0 {
                bracket = Some((bp, beta));
                break;
            }
        }
        prev = Some((beta, tc));
    }
    let (mut lo, mut hi) = bracket?;
    // Bisect at the SAME step as the final integration, so that halving
    // `d_theta` is a genuine convergence test of the whole solve rather than of
    // one integration downstream of a beta fitted at a different step.
    let theta_of = |b: f64| integrate_inward(m1, b, gamma, d_theta).map(|(tc, _, _, _)| tc);
    // theta_c(mu) = 0 analytically, but the shock relations are singular there
    // (M_n1 = 1 exactly), so the lower bracket's residual is taken from the
    // analytic value rather than from an integration that cannot run.
    let mut f_lo = theta_of(lo).unwrap_or(0.0) - theta_c_target;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        // Below or at the Mach angle there is no shock and the cone angle is
        // zero; the shock relations are singular exactly at mu, and bisection
        // lands there whenever the weak root is within one scan step of it.
        let f_mid = match theta_of(mid) {
            Some(tc) => tc - theta_c_target,
            None => -theta_c_target,
        };
        if (f_mid >= 0.0) == (f_lo >= 0.0) {
            lo = mid;
            f_lo = f_mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-14 {
            break;
        }
    }
    let beta = 0.5 * (lo + hi);
    let (theta_c, hist, p2_p1, m2) = integrate_inward(m1, beta, gamma, d_theta)?;
    let (_, _, delta) = oblique_shock(m1, beta, gamma)?;

    let g = gamma;
    let stag = |m: f64| 1.0 + 0.5 * (g - 1.0) * m * m;
    let exp = g / (g - 1.0);
    let mach_of = |vr: f64, vt: f64| {
        let v2 = vr * vr + vt * vt;
        (v2 / sound_speed_sq(g, vr, vt)).sqrt()
    };
    let profile: Vec<(f64, f64, f64)> = hist
        .iter()
        .map(|&(t, vr, vt)| {
            let m = mach_of(vr, vt);
            let p = p2_p1 * (stag(m2) / stag(m)).powf(exp);
            (t, p, m)
        })
        .collect();
    let (_, p_wall_over_p1, m_wall) = *profile.last().unwrap();
    let cp_wall = (p_wall_over_p1 - 1.0) / (0.5 * g * m1 * m1);

    Some(ConeSolution {
        m1,
        theta_c,
        beta,
        delta,
        p2_over_p1: p2_p1,
        m2,
        m_wall,
        p_wall_over_p1,
        cp_wall,
        profile,
    })
}

/// [`solve_cone_with_step`] at the default RK4 step of `1e-5` rad (≈ 0.00057°).
pub fn solve_cone(m1: f64, theta_c: f64, gamma: f64) -> Option<ConeSolution> {
    solve_cone_with_step(m1, theta_c, gamma, 1e-5)
}

/// Surface pressure ratio on a **2-D wedge** of the same half-angle (the weak
/// oblique-shock solution). Used only for the cone-vs-wedge inequality check.
pub fn wedge_surface_pressure(m1: f64, delta: f64, gamma: f64) -> Option<(f64, f64)> {
    let mu = (1.0 / m1).asin();
    let mut lo = mu + 1e-9;
    let mut hi = 0.5 * std::f64::consts::PI - 1e-9;
    let d_of = |b: f64| oblique_shock(m1, b, gamma).map(|(_, _, d)| d);
    // δ(β) rises from 0 at μ to δ_max then falls; bisect on the weak branch.
    let mut found = None;
    let n = 2000;
    let mut prev: Option<(f64, f64)> = None;
    for i in 0..=n {
        let b = lo + (hi - lo) * (i as f64 / n as f64);
        if let Some(d) = d_of(b) {
            if let Some((bp, dp)) = prev {
                if (dp - delta) * (d - delta) <= 0.0 {
                    found = Some((bp, b));
                    break;
                }
            }
            prev = Some((b, d));
        }
    }
    let (mut a, mut b) = found?;
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        let da = d_of(a)?;
        let dm = d_of(m)?;
        if (da - delta) * (dm - delta) <= 0.0 {
            b = m;
        } else {
            a = m;
        }
    }
    let beta = 0.5 * (a + b);
    let (p2_p1, _, _) = oblique_shock(m1, beta, gamma)?;
    lo = 0.0;
    hi = 0.0;
    let _ = (lo, hi);
    Some((p2_p1, beta))
}

/// Internal consistency checks on this integrator, run by the benchmark before
/// it trusts any reference number. Returns a human-readable report and a
/// pass/fail.
///
/// 1. **Step-size convergence.** Halving the RK4 step must move `β` and
///    `p_w/p₁` by less than `1e-7` (relative) — i.e. the ODE answer, not the
///    quadrature, is what the benchmark compares against.
/// 2. **Mach-angle limit.** As `θ_c → 0` the shock must approach the Mach angle
///    `μ = asin(1/M)` and the surface pressure must approach the free stream.
/// 3. **Three-dimensional relieving effect.** For the same half-angle and Mach
///    number, a cone must have *both* a weaker shock and a lower surface
///    pressure than a 2-D wedge (Anderson §10.4: "the three-dimensional
///    relieving effect"). This is the check that would catch a sign error in the
///    `cot θ` term — the only term that distinguishes the cone from the wedge.
pub fn self_check(gamma: f64) -> (Vec<String>, bool) {
    let mut out = Vec::new();
    let mut ok = true;

    for &m in &[2.0_f64, 4.0, 8.0] {
        for &tc_deg in &[10.0_f64, 20.0, 30.0] {
            let tc = tc_deg.to_radians();
            let a = match solve_cone_with_step(m, tc, gamma, 2e-5) {
                Some(s) => s,
                None => {
                    out.push(format!("M={m} theta_c={tc_deg}: NO SOLUTION"));
                    ok = false;
                    continue;
                }
            };
            let b = solve_cone_with_step(m, tc, gamma, 1e-5).unwrap();
            let d_beta = (a.beta - b.beta).abs() / b.beta;
            let d_p = (a.p_wall_over_p1 - b.p_wall_over_p1).abs() / b.p_wall_over_p1;
            // Tolerance 1e-7 relative, not 1e-9: the surface is located by
            // linear interpolation of the V_theta zero crossing, which is
            // O(h^2), so halving h moves theta_c (and hence p_w) by ~1e-10 rad
            // in absolute terms and a few times 1e-9 relative at the smallest
            // half-angles. 1e-7 is still four orders tighter than the 2 %
            // surface-pressure band this reference is used to gate.
            let conv = d_beta < 1e-7 && d_p < 1e-7;
            ok &= conv;

            // A 2-D wedge of the same half-angle may not exist: the maximum
            // attached deflection is smaller than the maximum cone half-angle
            // (at M = 2, delta_max ~ 23 deg < 30 deg). That a cone solution
            // exists where the wedge one does not is itself the relieving
            // effect, so the inequality is simply not applicable there.
            let wedge = wedge_surface_pressure(m, tc, gamma);
            let (relieving, wedge_txt) = match wedge {
                Some((p_wedge, beta_wedge)) => (
                    b.p_wall_over_p1 < p_wedge && b.beta < beta_wedge,
                    format!("wedge beta={:7.4}deg p/p1={:9.5}", beta_wedge.to_degrees(), p_wedge),
                ),
                None => (true, "wedge: shock detaches (n/a)".to_string()),
            };
            ok &= relieving;

            out.push(format!(
                "M={m:<4} theta_c={tc_deg:<4} beta={:7.4}deg p_w/p1={:9.5} M_w={:6.4} \
                 Cp={:7.5} | {wedge_txt} | step-conv {} relieving {}",
                b.beta.to_degrees(),
                b.p_wall_over_p1,
                b.m_wall,
                b.cp_wall,
                if conv { "ok" } else { "FAIL" },
                if relieving { "ok" } else { "FAIL" },
            ));
        }
        // Mach-angle limit, at 1 degree. (Smaller half-angles are not usable as
        // a check here: for a cone the shock-angle excess over the Mach angle is
        // very small and the bisection runs into the M_n1 = 1 singularity of the
        // shock relations, which is a limitation of the *iteration*, not of the
        // ODE. 1 degree is well clear of it and still an order of magnitude
        // below the smallest gated half-angle.)
        let mu = (1.0_f64 / m).asin();
        match solve_cone(m, 1.0_f64.to_radians(), gamma) {
            Some(s) => {
                let near = (s.beta - mu).to_degrees().abs() < 0.6
                    && (s.p_wall_over_p1 - 1.0).abs() < 0.1;
                ok &= near;
                out.push(format!(
                    "M={m:<4} theta_c=1deg: beta={:7.4}deg vs Mach angle {:7.4}deg \
                     (d={:+6.4}deg), p_w/p1={:8.5} (-> 1) | {}",
                    s.beta.to_degrees(),
                    mu.to_degrees(),
                    (s.beta - mu).to_degrees(),
                    s.p_wall_over_p1,
                    if near { "ok" } else { "FAIL" },
                ));
            }
            None => {
                ok = false;
                out.push(format!("M={m:<4} theta_c=1deg: NO SOLUTION | FAIL"));
            }
        }
    }
    (out, ok)
}
