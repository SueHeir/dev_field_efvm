//! Exact oblique-shock relations for a calorically-perfect ideal gas.
//!
//! Reference: J. D. Anderson, *Modern Compressible Flow: With Historical
//! Perspective*, 3rd ed., McGraw-Hill, 2003, §4.3 ("Oblique Shock Relations"),
//! Eqs. (4.7)–(4.11) and the θ–β–M relation Eq. (4.17). The same relations appear
//! as Eqs. (9.13)–(9.23) in Anderson, *Fundamentals of Aerodynamics*, 6th ed.
//!
//! Nothing in here is fitted or tuned: every number the benchmark compares
//! against is produced by these closed forms, which is what makes the evidence
//! tier **Analytical**.

/// θ(β) for a given upstream Mach number — Anderson Eq. (4.17):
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
/// out through (β − θ) — Anderson Eqs. (4.8)–(4.11).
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
