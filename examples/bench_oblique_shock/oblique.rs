//! Exact oblique-shock relations for a calorically-perfect ideal gas.
//!
//! # Provenance of these relations — read this before trusting the citation
//!
//! The goal for this benchmark asked for every relation to be taken from
//! Anderson, *Hypersonic and High-Temperature Gas Dynamics*, 2nd ed., AIAA,
//! 2006 (DOI 10.2514/4.861956 — `Anderson2006` in the fleet bibliography)
//! **by equation number**. That could not be done, and the honest thing is to
//! say so here rather than print a plausible-looking equation number:
//!
//! * `https://arc.aiaa.org/doi/book/10.2514/4.861956` answers **HTTP 403**; the
//!   book is paywalled and no copy exists on this machine.
//! * The obvious open-access fallback, NACA Report 1135 (*Equations, Tables, and
//!   Charts for Compressible Flow*, Ames Research Staff, 1953, NTRS
//!   19930091059), downloads as a **scanned image PDF with no text layer**, and
//!   there is no OCR on this box, so its printed equation numbers could not be
//!   read either.
//!
//! So the citation below names the relations and where they are standard, but
//! **no equation number is asserted from memory**. In place of a quoted equation
//! number, the implementation is held to something stronger and fully local:
//! `tests::matches_an_independent_numerical_jump_solution` re-solves the same
//! oblique shock from the **raw conservation laws** — mass, shock-normal
//! momentum, tangential-velocity invariance and energy, by damped Newton on a
//! numerical Jacobian — using none of the closed-form algebra in this file, and
//! requires agreement to 1e-10. A transcription error in any closed form fails
//! that test. See the README's "Provenance" section.
//!
//! The relations themselves are the standard oblique-shock relations for a
//! calorically-perfect ideal gas, given in every compressible-flow text
//! including Anderson2006 and Anderson, *Modern Compressible Flow*, 3rd ed.
//! (2003), §4.3.
//!
//! Nothing in here is fitted or tuned: every number the benchmark compares
//! against is produced by these closed forms, which is what makes the evidence
//! tier **Analytical**.

/// θ(β) for a given upstream Mach number — the θ–β–M relation:
///
/// ```text
/// tan θ = 2 cot β (M₁² sin²β − 1) / (M₁² (γ + cos 2β) + 2)
/// ```
///
/// `beta` and the return value are in radians.
pub fn theta_of_beta(m1: f64, beta: f64, gamma: f64) -> f64 {
    let m2 = m1 * m1;
    let num = 2.0 / beta.tan() * (m2 * beta.sin().powi(2) - 1.0);
    let den = m2 * (gamma + (2.0 * beta).cos()) + 2.0;
    (num / den).atan()
}

/// The Mach angle μ = asin(1/M₁) — the weak-solution branch of θ(β) starts here
/// (θ = 0) and rises monotonically to θ_max.
pub fn mach_angle(m1: f64) -> f64 {
    (1.0 / m1).asin()
}

/// β at which θ(β) is maximal (the detachment condition), found by golden-section
/// search on the unimodal θ(β) over [μ, π/2]. Returns `(beta_at_theta_max,
/// theta_max)` in radians.
pub fn detachment(m1: f64, gamma: f64) -> (f64, f64) {
    let (mut lo, mut hi) = (mach_angle(m1) + 1e-12, std::f64::consts::FRAC_PI_2 - 1e-12);
    // 200 ternary-search halvings is far more than enough for f64.
    for _ in 0..200 {
        let a = lo + (hi - lo) / 3.0;
        let b = hi - (hi - lo) / 3.0;
        if theta_of_beta(m1, a, gamma) < theta_of_beta(m1, b, gamma) {
            lo = a;
        } else {
            hi = b;
        }
    }
    let beta = 0.5 * (lo + hi);
    (beta, theta_of_beta(m1, beta, gamma))
}

/// The **weak** oblique-shock solution β for a given deflection θ (radians), by
/// bisection on the monotone branch [μ, β(θ_max)]. `None` if θ ≥ θ_max, i.e. the
/// shock would detach and no attached-wedge solution exists.
pub fn beta_weak(m1: f64, theta: f64, gamma: f64) -> Option<f64> {
    let (beta_max, theta_max) = detachment(m1, gamma);
    if theta >= theta_max {
        return None;
    }
    let (mut lo, mut hi) = (mach_angle(m1) + 1e-14, beta_max);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if theta_of_beta(m1, mid, gamma) < theta {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Exact post-shock state across an attached oblique shock.
#[derive(Clone, Copy, Debug)]
pub struct ObliqueExact {
    /// Shock-wave angle measured from the **upstream flow direction**, radians.
    pub beta: f64,
    /// Upstream Mach number normal to the shock, M₁ sin β.
    pub mn1: f64,
    pub p2_over_p1: f64,
    pub rho2_over_rho1: f64,
    pub t2_over_t1: f64,
    /// Downstream Mach number (total, not normal).
    pub m2: f64,
}

/// Normal-shock jumps applied to the shock-normal Mach number, then rotated back
/// out through (β − θ).
pub fn oblique_exact(m1: f64, theta: f64, gamma: f64) -> Option<ObliqueExact> {
    let beta = beta_weak(m1, theta, gamma)?;
    let mn1 = m1 * beta.sin();
    let mn1_sq = mn1 * mn1;
    let rho2_over_rho1 = ((gamma + 1.0) * mn1_sq) / ((gamma - 1.0) * mn1_sq + 2.0);
    let p2_over_p1 = 1.0 + 2.0 * gamma / (gamma + 1.0) * (mn1_sq - 1.0);
    let t2_over_t1 = p2_over_p1 / rho2_over_rho1;
    let mn2 = ((1.0 + 0.5 * (gamma - 1.0) * mn1_sq) / (gamma * mn1_sq - 0.5 * (gamma - 1.0))).sqrt();
    let m2 = mn2 / (beta - theta).sin();
    Some(ObliqueExact { beta, mn1, p2_over_p1, rho2_over_rho1, t2_over_t1, m2 })
}

#[cfg(test)]
mod tests {
    use super::*;
    const G: f64 = 1.4;
    fn deg(r: f64) -> f64 {
        r.to_degrees()
    }

    /// Anderson, *Modern Compressible Flow* 3rd ed., Example 4.4 / the standard
    /// θ–β–M chart: M₁ = 2, θ = 10° gives β ≈ 39.3°.
    #[test]
    fn textbook_m2_theta10() {
        let b = beta_weak(2.0, 10f64.to_radians(), G).unwrap();
        assert!((deg(b) - 39.3).abs() < 0.1, "beta = {}", deg(b));
    }

    /// Maximum deflection angles off the θ–β–M chart: θ_max ≈ 22.97° at M = 2,
    /// ≈ 34.07° at M = 3, ≈ 41.12° at M = 5, approaching 45.58° as M → ∞.
    #[test]
    fn theta_max_matches_chart() {
        for (m, expect) in [(2.0, 22.97), (3.0, 34.07), (5.0, 41.12)] {
            let (_, tmax) = detachment(m, G);
            assert!((deg(tmax) - expect).abs() < 0.05, "M={m}: theta_max = {}", deg(tmax));
        }
        let (_, tinf) = detachment(1.0e6, G);
        assert!((deg(tinf) - 45.58).abs() < 0.05, "theta_max(inf) = {}", deg(tinf));
    }

    /// At β = 90° the oblique relations must degenerate to the normal shock. For
    /// M = 2 the normal-shock tables give p₂/p₁ = 4.5, ρ₂/ρ₁ = 2.6667,
    /// T₂/T₁ = 1.6875, M₂ = 0.5774.
    #[test]
    fn normal_shock_limit() {
        let beta = std::f64::consts::FRAC_PI_2;
        let mn1 = 2.0 * beta.sin();
        let mn1_sq = mn1 * mn1;
        let rho = ((G + 1.0) * mn1_sq) / ((G - 1.0) * mn1_sq + 2.0);
        let p = 1.0 + 2.0 * G / (G + 1.0) * (mn1_sq - 1.0);
        let mn2 = ((1.0 + 0.5 * (G - 1.0) * mn1_sq) / (G * mn1_sq - 0.5 * (G - 1.0))).sqrt();
        assert!((p - 4.5).abs() < 1e-9, "p2/p1 = {p}");
        assert!((rho - 8.0 / 3.0).abs() < 1e-9, "rho2/rho1 = {rho}");
        assert!((p / rho - 1.6875).abs() < 1e-9);
        assert!((mn2 - 0.57735).abs() < 1e-5, "M2 = {mn2}");
    }

    /// A vanishing deflection must give the Mach angle and no jump at all.
    #[test]
    fn weak_limit_is_the_mach_wave() {
        let e = oblique_exact(3.0, 1e-9, G).unwrap();
        assert!((deg(e.beta) - deg(mach_angle(3.0))).abs() < 1e-3);
        assert!((e.p2_over_p1 - 1.0).abs() < 1e-6);
        assert!((e.m2 - 3.0).abs() < 1e-5);
    }

    /// θ above θ_max has no attached solution — the near-detachment entry in the
    /// sweep relies on this boundary being exact.
    #[test]
    fn detached_has_no_weak_solution() {
        assert!(beta_weak(2.0, 23.5f64.to_radians(), G).is_none());
        assert!(beta_weak(2.0, 22.0f64.to_radians(), G).is_some());
    }

    // ── independent numerical solution of the jump conditions ───────────────
    //
    // This exists because the equation numbers in the cited edition could not be
    // obtained (see the module header). Instead of trusting a transcription, the
    // closed forms above are checked against the conservation laws themselves,
    // solved numerically with none of the oblique-shock algebra:
    //
    //   mass            ρ₂ u_n2            = ρ₁ u_n1
    //   normal momentum p₂ + ρ₂ u_n2²      = p₁ + ρ₁ u_n1²
    //   energy          h₂ + u_n2²/2       = h₁ + u_n1²/2,   h = γ/(γ−1) · p/ρ
    //   tangential      u_t2               = u_t1            (imposed, not solved)
    //
    // for the three unknowns (ρ₂, p₂, u_n2) at a trial wave angle β, by damped
    // Newton on a *finite-difference* Jacobian. The resulting deflection
    // δ(β) = β − atan(u_n2 / u_t1) is then driven to the wedge angle θ by
    // bisection. Nothing here references θ–β–M, the density-ratio formula or
    // the M_n2 formula.

    /// Solve the three jump conditions at a fixed β from one starting guess.
    /// `None` if Newton did not converge, or converged to an expansion.
    /// Upstream is (ρ₁, p₁) with speed `v1`.
    fn newton_jump_from(
        rho1: f64,
        p1: f64,
        v1: f64,
        beta: f64,
        gamma: f64,
        guess: [f64; 3],
    ) -> Option<[f64; 3]> {
        let un1 = v1 * beta.sin();
        let h = |p: f64, r: f64| gamma / (gamma - 1.0) * p / r;
        // Residuals of the three conservation laws.
        let res = |x: [f64; 3]| -> [f64; 3] {
            let [r2, p2, un2] = x;
            [
                r2 * un2 - rho1 * un1,
                (p2 + r2 * un2 * un2) - (p1 + rho1 * un1 * un1),
                (h(p2, r2) + 0.5 * un2 * un2) - (h(p1, rho1) + 0.5 * un1 * un1),
            ]
        };
        let mut x = guess;
        let mut converged = false;
        for _ in 0..500 {
            let f = res(x);
            let norm = f.iter().map(|v| v.abs()).fold(0.0, f64::max);
            // Scale-aware: the three residuals carry different units.
            let scale = [rho1 * un1, p1 + rho1 * un1 * un1, h(p1, rho1)];
            if (0..3).all(|k| f[k].abs() <= 1e-14 * scale[k].abs()) {
                converged = true;
                break;
            }
            // Finite-difference Jacobian.
            let mut jac = [[0.0f64; 3]; 3];
            for c in 0..3 {
                let eps = 1e-7 * x[c].abs().max(1e-30);
                let mut xp = x;
                xp[c] += eps;
                let fp = res(xp);
                for r in 0..3 {
                    jac[r][c] = (fp[r] - f[r]) / eps;
                }
            }
            // Gaussian elimination with partial pivoting on jac · dx = −f.
            let mut a = [[0.0f64; 4]; 3];
            for r in 0..3 {
                for c in 0..3 {
                    a[r][c] = jac[r][c];
                }
                a[r][3] = -f[r];
            }
            for col in 0..3 {
                let piv = (col..3).max_by(|&i, &j| {
                    a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap()
                }).unwrap();
                a.swap(col, piv);
                assert!(a[col][col].abs() > 0.0, "singular Jacobian");
                for r in 0..3 {
                    if r == col {
                        continue;
                    }
                    let m = a[r][col] / a[col][col];
                    for c in col..4 {
                        a[r][c] -= m * a[col][c];
                    }
                }
            }
            let dx = [a[0][3] / a[0][0], a[1][3] / a[1][1], a[2][3] / a[2][2]];
            // Damp so no component can change by more than 50 % in one step, and
            // so ρ₂, p₂ stay positive.
            let mut lam = 1.0f64;
            for k in 0..3 {
                if dx[k] != 0.0 {
                    lam = lam.min((0.5 * x[k].abs() / dx[k].abs()).max(1e-6));
                }
            }
            for k in 0..3 {
                x[k] += lam * dx[k];
            }
            let _ = norm;
        }
        if !converged {
            return None;
        }
        // Entropy condition: a shock compresses, so reject an expansion root.
        // The 1e-6 slack is not sloppiness: at β -> μ the compressive and trivial
        // roots merge, the Jacobian becomes singular, and Newton can only get ρ₂
        // to ~5e-8 of ρ₁ there, which is numerically zero wave strength.
        if x[0] < rho1 * (1.0 - 1e-6) {
            return None;
        }
        Some(x)
    }

    /// Solve the jump conditions at a fixed β, returning `(ρ₂, p₂, u_n2)` for the
    /// **compressive** root.
    ///
    /// The three conservation equations have exactly two roots: the trivial
    /// no-shock one (ρ₁, p₁, u_n1) and the shock. A single Newton start can slide
    /// to the trivial one when the wave is weak relative to the guess — it does,
    /// at M = 8 — so this multi-starts over a fixed geometric ladder of
    /// compression ratios and keeps the converged root with the largest ρ₂. No
    /// closed form picks the guesses, so the *answer* still comes only from the
    /// residuals. If nothing converges to a compression the trivial root is
    /// returned, which is the correct answer for β <= μ.
    fn jump_at_beta_numeric(
        rho1: f64,
        p1: f64,
        v1: f64,
        beta: f64,
        gamma: f64,
    ) -> (f64, f64, f64) {
        let un1 = v1 * beta.sin();
        let mut best: Option<[f64; 3]> = None;
        for (fr, fp) in [
            (1.02, 1.05),
            (1.1, 1.2),
            (1.3, 1.7),
            (1.7, 2.8),
            (2.3, 5.0),
            (3.0, 10.0),
            (4.0, 30.0),
            (5.0, 90.0),
            (5.8, 300.0),
        ] {
            let guess = [fr * rho1, fp * p1, un1 / fr];
            if let Some(x) = newton_jump_from(rho1, p1, v1, beta, gamma, guess) {
                if x[0] > rho1 * (1.0 + 1e-6) && best.map_or(true, |b: [f64; 3]| x[0] > b[0]) {
                    best = Some(x);
                }
            }
        }
        match best {
            Some(x) => (x[0], x[1], x[2]),
            None => (rho1, p1, un1),
        }
    }

    /// The closed forms in this file must agree with a solution built only from
    /// the conservation laws. This is what stands in for a quoted equation
    /// number: a transcription slip in `theta_of_beta`, `oblique_exact` or the
    /// bisection in `beta_weak` cannot survive it.
    #[test]
    fn matches_an_independent_numerical_jump_solution() {
        let (rho1, p1) = (1.225, 101_325.0);
        for m1 in [1.8, 2.0, 3.0, 5.0, 8.0] {
            let a1 = (G * p1 / rho1).sqrt();
            let v1 = m1 * a1;
            // Deflection produced by a trial wave angle, from the numeric jump.
            let delta_of_beta = |beta: f64| {
                let (_, _, un2) = jump_at_beta_numeric(rho1, p1, v1, beta, G);
                let ut = v1 * beta.cos();
                beta - un2.atan2(ut)
            };
            for theta_deg in [5.0f64, 10.0, 15.0, 20.0] {
                let theta = theta_deg.to_radians();
                let closed = match oblique_exact(m1, theta, G) {
                    Some(e) => e,
                    None => continue, // detached at this (M, theta); nothing to compare
                };
                // Bisect beta on the weak branch for delta(beta) == theta, using
                // only the numeric jump.
                let (mut lo, mut hi) = (mach_angle(m1) + 1e-6, closed.beta + 0.2);
                assert!(delta_of_beta(lo) < theta, "weak branch does not bracket theta");
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if delta_of_beta(mid) < theta {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let beta_num = 0.5 * (lo + hi);
                let (rho2, p2, un2) = jump_at_beta_numeric(rho1, p1, v1, beta_num, G);
                // At the *answer* the wave must be a genuine compression, not the
                // trivial root the bracket's lower end legitimately contains.
                assert!(
                    rho2 > 1.05 * rho1 && p2 > 1.05 * p1,
                    "M={m1} theta={theta_deg}: numeric solve found a non-shock \
                     (rho2/rho1 = {}, p2/p1 = {})",
                    rho2 / rho1,
                    p2 / p1
                );
                let ut = v1 * beta_num.cos();
                let a2 = (G * p2 / rho2).sqrt();
                let m2_num = (un2 * un2 + ut * ut).sqrt() / a2;

                let rel = |a: f64, b: f64| ((a - b) / b).abs();
                assert!(
                    rel(beta_num, closed.beta) < 1e-10,
                    "M={m1} theta={theta_deg}: beta numeric {} vs closed {}",
                    beta_num.to_degrees(),
                    closed.beta.to_degrees()
                );
                assert!(
                    rel(p2 / p1, closed.p2_over_p1) < 1e-10,
                    "M={m1} theta={theta_deg}: p2/p1 numeric {} vs closed {}",
                    p2 / p1,
                    closed.p2_over_p1
                );
                assert!(
                    rel(rho2 / rho1, closed.rho2_over_rho1) < 1e-10,
                    "M={m1} theta={theta_deg}: rho2/rho1 numeric {} vs closed {}",
                    rho2 / rho1,
                    closed.rho2_over_rho1
                );
                assert!(
                    rel(m2_num, closed.m2) < 1e-10,
                    "M={m1} theta={theta_deg}: M2 numeric {m2_num} vs closed {}",
                    closed.m2
                );
                // T2/T1 follows from the same two, so check it closes too.
                assert!(
                    rel((p2 / p1) / (rho2 / rho1), closed.t2_over_t1) < 1e-10,
                    "M={m1} theta={theta_deg}: T2/T1 mismatch"
                );
            }
        }
    }

    /// Round trip: θ(β_weak(θ)) == θ.
    #[test]
    fn theta_beta_round_trip() {
        for m in [1.5, 2.0, 3.0, 5.0, 8.0] {
            let (_, tmax) = detachment(m, G);
            for frac in [0.05, 0.3, 0.6, 0.9, 0.99] {
                let theta = frac * tmax;
                let b = beta_weak(m, theta, G).unwrap();
                assert!(
                    (theta_of_beta(m, b, G) - theta).abs() < 1e-12,
                    "M={m} theta={}",
                    deg(theta)
                );
            }
        }
    }
}
