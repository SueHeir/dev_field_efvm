//! Exact centred (Prandtl–Meyer) expansion fan for a calorically perfect gas.
//!
//! **Primary source.** J. D. Anderson, Jr., *Modern Compressible Flow: With
//! Historical Perspective*, 3rd ed., McGraw-Hill, 2003, §4.14 "Prandtl-Meyer
//! Expansion Waves" (pp. 167–173). The relations below are cited by
//! equation or item number, with nothing fitted:
//!
//! | quantity | equation |
//! |---|---|
//! | Mach angle `μ = arcsin(1/M)` | Eq. (4.1), quoted again on p. 170 |
//! | Prandtl–Meyer function `ν(M)` | **Eq. (4.44)** |
//! | `ν(M₂) = ν(M₁) + θ` across the fan | **Eq. (4.45)** |
//! | fan bounded by `μ₁` upstream and `μ₂` downstream | §4.14 item 3, p. 168 |
//! | the expansion is isentropic (`ds = 0` on each Mach wave) | §4.14 item 5, p. 168 |
//! | `T₀/T = 1 + ½(γ−1)M²` | Eq. (3.28) |
//! | `p₀/p = [1 + ½(γ−1)M²]^{γ/(γ−1)}` | Eq. (3.30) |
//! | `ρ₀/ρ = [1 + ½(γ−1)M²]^{1/(γ−1)}` | Eq. (3.31) |
//!
//! Because the fan is isentropic, `p₀` and `T₀` are constant through it, so
//! Eqs. (3.28)/(3.30)/(3.31) give the ratios across the fan directly from `M₁`
//! and `M`.
//!
//! The goal brief offered "Anderson 2006 or Liepmann and Roshko". `[Anderson2006]`
//! is *Hypersonic and High-Temperature Gas Dynamics*,
//! 2nd ed. (AIAA, 2006), which covers the same material but whose equation
//! numbers were not checked for this benchmark. The 3rd edition of *Modern
//! Compressible Flow* is cited instead: the author of this benchmark recorded
//! reading the equations above in the book. No record of the copy was kept, and
//! the reading has not been confirmed since. The formulas are standard. The unit
//! tests below check `ν`, `μ` and the fan angles against cited or widely tabulated
//! values, and the isentropic ratios against exact values of Eqs. (3.28), (3.30)
//! and (3.31) worked out by hand.
//!
//! ## Frame and angle convention
//!
//! All angles here are **polar angles φ about the corner, measured from the
//! downstream wall direction** (the "wall frame", which is the frame the solver
//! runs in — see `main.rs`). Anderson's figure 4.32 measures the Mach-line
//! angles from the *upstream* flow direction instead; the two differ by the turn
//! angle θ:
//!
//! ```text
//!   φ_lead  = μ₁ + θ          (Anderson's "forward Mach line" angle μ₁)
//!   φ_trail = μ₂              (Anderson's "rearward Mach line" angle μ₂ − θ)
//! ```
//!
//! The worked example of §4.14 (p. 172: M₁ = 1.5, θ = 20° → forward 41.81°,
//! rearward 6.95°) pins both conventions, and is a unit test below.

#![allow(dead_code)]

/// `ν(M)`, Anderson Eq. (4.44). Radians. `M ≥ 1` required.
pub fn nu(m: f64, gamma: f64) -> f64 {
    debug_assert!(m >= 1.0, "nu(M) is defined for M >= 1, got {m}");
    let k = ((gamma + 1.0) / (gamma - 1.0)).sqrt();
    let s = (m * m - 1.0).max(0.0);
    k * (s.sqrt() / k).atan() - s.sqrt().atan()
}

/// Mach angle `μ = arcsin(1/M)`, Anderson Eq. (4.1). Radians.
pub fn mach_angle(m: f64) -> f64 {
    debug_assert!(m >= 1.0, "the Mach angle is defined for M >= 1, got {m}");
    (1.0 / m).asin()
}

/// `ν(M → ∞) = (π/2)(√((γ+1)/(γ−1)) − 1)`: the largest turn a supersonic stream
/// can make before it would have to expand to zero pressure. 130.454° at γ = 1.4.
pub fn nu_max(gamma: f64) -> f64 {
    0.5 * std::f64::consts::PI * (((gamma + 1.0) / (gamma - 1.0)).sqrt() - 1.0)
}

/// Invert Eq. (4.44) for `M`. `ν` is strictly increasing on `M ≥ 1`, so plain
/// bisection is both robust and (at 200 halvings of `[1, 10^6]`) exact to f64.
pub fn m_from_nu(nu_target: f64, gamma: f64) -> Option<f64> {
    if nu_target < 0.0 || nu_target >= nu_max(gamma) {
        return None;
    }
    let (mut lo, mut hi) = (1.0_f64, 1.0e6_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if nu(mid, gamma) < nu_target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Isentropic ratios from `M₁` to `M` at constant `p₀`, `T₀`
/// (Anderson Eqs. (3.28), (3.30), (3.31)). Returns `(p/p₁, ρ/ρ₁, T/T₁)`.
pub fn isentropic_ratios(m1: f64, m: f64, gamma: f64) -> (f64, f64, f64) {
    let c = 0.5 * (gamma - 1.0);
    let r = (1.0 + c * m1 * m1) / (1.0 + c * m * m);
    (r.powf(gamma / (gamma - 1.0)), r.powf(1.0 / (gamma - 1.0)), r)
}

/// `|d ln p / d ln M|` and `|d ln ρ / d ln M|` along an isentrope. Used to turn a
/// stated Mach-number band into the matching pressure/density bands at a given
/// ray, because the dominant error mode inside the fan is an angular
/// misplacement of the fan, which moves `M` and then moves `p` and `ρ` through
/// exactly these derivatives.
pub fn isentropic_sensitivity(m: f64, gamma: f64) -> (f64, f64) {
    let c = 0.5 * (gamma - 1.0);
    let base = 2.0 * c * m * m / (1.0 + c * m * m);
    (base * gamma / (gamma - 1.0), base / (gamma - 1.0))
}

/// The complete exact fan for a given `(M₁, θ)`.
#[derive(Clone, Copy, Debug)]
pub struct Fan {
    pub m1: f64,
    pub theta: f64,
    pub gamma: f64,
    pub nu1: f64,
    pub nu2: f64,
    pub m2: f64,
    /// `μ₁ = arcsin(1/M₁)`.
    pub mu1: f64,
    /// `μ₂ = arcsin(1/M₂)`.
    pub mu2: f64,
    /// Leading (forward) characteristic, polar angle in the wall frame: `μ₁ + θ`.
    pub phi_lead: f64,
    /// Trailing (rearward) characteristic, polar angle in the wall frame: `μ₂`.
    pub phi_trail: f64,
    pub p2_over_p1: f64,
    pub rho2_over_rho1: f64,
    pub t2_over_t1: f64,
}

impl Fan {
    /// Angular width of the fan, `φ_lead − φ_trail`. Always positive.
    pub fn width(&self) -> f64 {
        self.phi_lead - self.phi_trail
    }
    /// Normalised fan coordinate: 0 on the trailing characteristic, 1 on the
    /// leading one.
    pub fn xi_of_phi(&self, phi: f64) -> f64 {
        (phi - self.phi_trail) / self.width()
    }
    /// Polar angle of the ray at normalised fan coordinate `ξ`.
    pub fn phi_of_xi(&self, xi: f64) -> f64 {
        self.phi_trail + xi * self.width()
    }
}

/// Build the exact fan. `None` when the turn exceeds `ν_max − ν(M₁)`, i.e. when
/// no steady expansion to a finite pressure exists.
pub fn fan(m1: f64, theta: f64, gamma: f64) -> Option<Fan> {
    if m1 <= 1.0 || theta <= 0.0 {
        return None;
    }
    let nu1 = nu(m1, gamma);
    let nu2 = nu1 + theta; // Eq. (4.45)
    let m2 = m_from_nu(nu2, gamma)?;
    let (p, rho, t) = isentropic_ratios(m1, m2, gamma);
    let (mu1, mu2) = (mach_angle(m1), mach_angle(m2));
    Some(Fan {
        m1,
        theta,
        gamma,
        nu1,
        nu2,
        m2,
        mu1,
        mu2,
        phi_lead: mu1 + theta,
        phi_trail: mu2,
        p2_over_p1: p,
        rho2_over_rho1: rho,
        t2_over_t1: t,
    })
}

/// Exact state on one ray through the centred fan.
#[derive(Clone, Copy, Debug)]
pub struct RayState {
    /// Local Mach number.
    pub m: f64,
    /// Local flow angle in the wall frame (θ on the leading characteristic,
    /// 0 on the trailing one), radians.
    pub flow_angle: f64,
    pub p_over_p1: f64,
    pub rho_over_rho1: f64,
    pub t_over_t1: f64,
}

/// Exact state on the ray at polar angle `φ` (wall frame).
///
/// Inside the fan the solution is self-similar in `φ` alone. Each ray *is* a
/// Mach line of the local flow, so it is inclined at `μ(M)` to the local flow
/// direction `χ` (§4.14 item 3), and Eq. (4.45) applied between the leading
/// characteristic and the ray gives `ν(M) = ν(M₁) + (θ − χ)`. Eliminating `χ`:
///
/// ```text
///   φ(M) = θ + ν(M₁) − ν(M) + arcsin(1/M)
/// ```
///
/// which is strictly decreasing in `M` (`dν/dM > 0`, `dμ/dM < 0`), equals
/// `θ + μ₁ = φ_lead` at `M = M₁` and `μ₂ = φ_trail` at `M = M₂`. Bisection on
/// `M ∈ [M₁, M₂]` therefore inverts it uniquely.
///
/// Outside the fan the uniform upstream (`φ ≥ φ_lead`) or downstream
/// (`φ ≤ φ_trail`) state is returned, so this is the exact solution of the whole
/// quarter-plane, not only of the fan interior.
pub fn state_on_ray(f: &Fan, phi: f64) -> RayState {
    if phi >= f.phi_lead {
        return RayState {
            m: f.m1,
            flow_angle: f.theta,
            p_over_p1: 1.0,
            rho_over_rho1: 1.0,
            t_over_t1: 1.0,
        };
    }
    if phi <= f.phi_trail {
        return RayState {
            m: f.m2,
            flow_angle: 0.0,
            p_over_p1: f.p2_over_p1,
            rho_over_rho1: f.rho2_over_rho1,
            t_over_t1: f.t2_over_t1,
        };
    }
    let phi_of = |m: f64| f.theta + f.nu1 - nu(m, f.gamma) + mach_angle(m);
    let (mut lo, mut hi) = (f.m1, f.m2); // φ(lo) = φ_lead > φ > φ_trail = φ(hi)
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if phi_of(mid) > phi {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let m = 0.5 * (lo + hi);
    let (p, rho, t) = isentropic_ratios(f.m1, m, f.gamma);
    RayState {
        m,
        flow_angle: f.theta - (nu(m, f.gamma) - f.nu1),
        p_over_p1: p,
        rho_over_rho1: rho,
        t_over_t1: t,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const G: f64 = 1.4;
    fn deg(r: f64) -> f64 {
        r.to_degrees()
    }
    fn rad(d: f64) -> f64 {
        d.to_radians()
    }

    /// ν(1) = 0 is the integration constant Anderson chooses under Eq. (4.44),
    /// and ν is strictly increasing.
    #[test]
    fn nu_is_zero_at_sonic_and_increasing() {
        assert!(nu(1.0, G).abs() < 1e-15);
        let mut prev = -1.0;
        for i in 0..400 {
            let m = 1.0 + 0.05 * i as f64;
            let v = nu(m, G);
            assert!(v > prev, "nu not increasing at M = {m}");
            prev = v;
        }
        assert!(prev < nu_max(G));
    }

    /// `ν_max` at γ = 1.4 is the textbook 130.45°, and ν approaches it.
    #[test]
    fn nu_max_matches_closed_form() {
        assert!((deg(nu_max(G)) - 130.4541).abs() < 1e-3, "{}", deg(nu_max(G)));
        assert!(deg(nu(1.0e6, G)) > 130.45);
    }

    /// **Pinned against the values cited from Table A.5** (γ = 1.4) and
    /// the §4.14 worked example (p. 172): ν(1.5) = 11.91°,
    /// μ(1.5) = 41.81°. At M = 2, 3 and 5 the values are
    /// widely tabulated ones. All are given to 0.01°, so 0.01° is the tolerance.
    #[test]
    fn nu_and_mu_match_tabulated_values() {
        assert!((deg(nu(1.5, G)) - 11.91).abs() <= 0.01, "{}", deg(nu(1.5, G)));
        assert!((deg(mach_angle(1.5)) - 41.81).abs() <= 0.01);
        // Widely tabulated values at the three sweep Mach numbers.
        for (m, nu_deg, mu_deg) in [(2.0, 26.38, 30.00), (3.0, 49.76, 19.47), (5.0, 76.92, 11.54)] {
            assert!((deg(nu(m, G)) - nu_deg).abs() <= 0.01, "nu({m}) = {}", deg(nu(m, G)));
            assert!((deg(mach_angle(m)) - mu_deg).abs() <= 0.01);
        }
    }

    /// **The whole §4.14 worked example (p. 172), end to end.** M₁ = 1.5 turned
    /// through θ = 20°: Anderson gets ν₂ = 31.91°, M₂ = 2.207, μ₂ = 26.95°,
    /// forward Mach line at 41.81° and rearward at 6.95° to the upstream flow.
    /// This is the single check that the *convention* is right, not just the
    /// formula — a sign error in φ_lead/φ_trail cannot survive it.
    #[test]
    fn anderson_worked_example_4_14() {
        let f = fan(1.5, rad(20.0), G).expect("attached fan exists");
        assert!((deg(f.nu2) - 31.91).abs() <= 0.01, "nu2 = {}", deg(f.nu2));
        assert!((f.m2 - 2.207).abs() <= 0.001, "M2 = {}", f.m2);
        assert!((deg(f.mu2) - 26.95).abs() <= 0.01, "mu2 = {}", deg(f.mu2));
        // Anderson's convention: angles to the UPSTREAM flow direction.
        assert!((deg(f.phi_lead - f.theta) - 41.81).abs() <= 0.01);
        assert!((deg(f.phi_trail - f.theta) - 6.95).abs() <= 0.01);
        // Wall-frame convention used by the solver.
        assert!((deg(f.phi_lead) - 61.81).abs() <= 0.01);
        assert!((deg(f.phi_trail) - 26.95).abs() <= 0.01);
    }

    /// The self-similar ray solution degenerates to the uniform states exactly on
    /// the two characteristics, which is the consistency condition between
    /// `state_on_ray` and `fan`.
    #[test]
    fn ray_solution_matches_fan_edges() {
        for (m1, th) in [(2.0, 10.0), (2.0, 20.0), (3.0, 20.0), (5.0, 10.0), (5.0, 20.0)] {
            let f = fan(m1, rad(th), G).unwrap();
            let lead = state_on_ray(&f, f.phi_lead - 1e-12);
            let trail = state_on_ray(&f, f.phi_trail + 1e-12);
            assert!((lead.m - f.m1).abs() < 1e-6, "lead M = {}", lead.m);
            assert!((lead.p_over_p1 - 1.0).abs() < 1e-6);
            assert!((lead.flow_angle - f.theta).abs() < 1e-8);
            assert!((trail.m - f.m2).abs() < 1e-6, "trail M = {}", trail.m);
            assert!((trail.p_over_p1 - f.p2_over_p1).abs() < 1e-8);
            assert!(trail.flow_angle.abs() < 1e-8);
        }
    }

    /// Through the fan, M rises monotonically with falling φ while p, ρ and T
    /// fall, and the flow angle sweeps θ → 0 — §4.14 items 1, 2 and 4.
    #[test]
    fn fan_is_monotone_and_expanding() {
        let f = fan(3.0, rad(20.0), G).unwrap();
        let (mut m_prev, mut p_prev) = (f.m1 - 1e-9, 1.0 + 1e-9);
        for i in 0..=200 {
            let xi = 1.0 - i as f64 / 200.0;
            let s = state_on_ray(&f, f.phi_of_xi(xi));
            assert!(s.m > m_prev, "M not increasing at xi = {xi}");
            assert!(s.p_over_p1 < p_prev, "p not decreasing at xi = {xi}");
            assert!(s.flow_angle >= -1e-12 && s.flow_angle <= f.theta + 1e-12);
            m_prev = s.m;
            p_prev = s.p_over_p1;
        }
        assert!((m_prev - f.m2).abs() < 1e-9);
    }

    /// The exact fan is isentropic by construction: `p/ρ^γ` is constant on every
    /// ray to round-off. This is the reference against which the solver's
    /// entropy rise is measured, so it must carry no entropy error of its own.
    #[test]
    fn exact_fan_carries_no_entropy() {
        for (m1, th) in [(2.0, 20.0), (5.0, 20.0)] {
            let f = fan(m1, rad(th), G).unwrap();
            for i in 0..=100 {
                let s = state_on_ray(&f, f.phi_of_xi(i as f64 / 100.0));
                let ds_over_cv = (s.p_over_p1 / s.rho_over_rho1.powf(G)).ln();
                assert!(ds_over_cv.abs() < 1e-13, "ds/cv = {ds_over_cv}");
            }
        }
    }

    /// A turn larger than ν_max − ν(M₁) has no solution and must be refused, not
    /// silently clipped. At M₁ = 5, ν₁ = 76.92°, so 60° is impossible.
    #[test]
    fn overturn_is_refused() {
        assert!(fan(5.0, rad(53.5), G).is_some());
        assert!(fan(5.0, rad(60.0), G).is_none());
        assert!(m_from_nu(nu_max(G) + 1e-9, G).is_none());
    }

    /// `m_from_nu` really inverts `nu`.
    #[test]
    fn nu_inversion_round_trips() {
        for i in 1..=60 {
            let m = 1.0 + 0.2 * i as f64;
            let back = m_from_nu(nu(m, G), G).unwrap();
            assert!((back - m).abs() < 1e-9, "M {m} -> {back}");
        }
    }

    /// Eqs. (3.28), (3.30) and (3.31) at γ = 1.4 against exact fractions worked out
    /// by hand. `T₀/T = 1 + M²/5`: 9/5 at M = 2 and 14/5 at M = 3. At M² = 15 it is
    /// 4, so `p₀/p = 4^(7/2) = 128` and `ρ₀/ρ = 4^(5/2) = 32`. The stagnation state
    /// is the one at M = 0.
    #[test]
    fn isentropic_ratios_match_exact_fractions() {
        let close = |got: f64, want: f64| assert!((got / want - 1.0).abs() < 1e-12, "{got} vs {want}");
        close(isentropic_ratios(2.0, 0.0, G).2, 9.0 / 5.0);
        close(isentropic_ratios(3.0, 0.0, G).2, 14.0 / 5.0);
        let (p, rho, t) = isentropic_ratios(15f64.sqrt(), 0.0, G);
        close(t, 4.0);
        close(p, 128.0);
        close(rho, 32.0);
    }

    /// The stated sensitivity really is the local logarithmic derivative of the
    /// isentropic ratios — checked by finite difference, because the band
    /// formula in `sweep.py` depends on it.
    #[test]
    fn sensitivity_matches_finite_difference() {
        for m in [1.5, 2.0, 3.0, 5.0, 8.0] {
            let h = 1e-6 * m;
            let (pp, rp, _) = isentropic_ratios(2.0, m + h, G);
            let (pm_, rm, _) = isentropic_ratios(2.0, m - h, G);
            let dlnp = (pp.ln() - pm_.ln()) / ((m + h).ln() - (m - h).ln());
            let dlnr = (rp.ln() - rm.ln()) / ((m + h).ln() - (m - h).ln());
            let (ap, ar) = isentropic_sensitivity(m, G);
            assert!((dlnp.abs() - ap).abs() < 1e-5 * ap, "p at M {m}: {dlnp} vs {ap}");
            assert!((dlnr.abs() - ar).abs() < 1e-5 * ar, "rho at M {m}: {dlnr} vs {ar}");
        }
    }
}
