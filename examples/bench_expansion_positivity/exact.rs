//! Exact centred (Prandtl–Meyer) expansion fan, for the reference field this
//! benchmark measures its L1 error against.
//!
//! **Primary source.** J. D. Anderson, Jr., *Modern Compressible Flow: With
//! Historical Perspective*, 3rd ed., McGraw-Hill, 2003, §4.14 "Prandtl-Meyer
//! Expansion Waves" (pp. 167–173), plus the isentropic relations of §3.3. Every
//! relation here is one numbered equation of that book, transcribed:
//!
//! | quantity | equation |
//! |---|---|
//! | Mach angle `μ = arcsin(1/M)` | Eq. (4.1) |
//! | Prandtl–Meyer function `ν(M)` | Eq. (4.44) |
//! | `ν(M₂) = ν(M₁) + θ` across the fan | Eq. (4.45) |
//! | fan bounded by `μ₁` upstream, `μ₂` downstream | §4.14 item 3, p. 168 |
//! | `T₀/T = 1 + ½(γ−1)M²` | Eq. (3.28) |
//! | `p₀/p = [1 + ½(γ−1)M²]^{γ/(γ−1)}` | Eq. (3.30) |
//! | `ρ₀/ρ = [1 + ½(γ−1)M²]^{1/(γ−1)}` | Eq. (3.31) |
//!
//! ## Why this is a second copy of maths that already exists in the repo
//!
//! `examples/bench_prandtl_meyer/pm.rs` holds the same closed form. That
//! benchmark is owned by a concurrent goal and this one must not depend on its
//! files — a `#[path]` include across example directories would make this gate
//! break when that directory is reorganised, and would make two benchmarks share
//! a mutable file neither owns. The duplication is deliberate and temporary: the
//! right home for it is a crate, and a `PROMOTE:` follow-up says so. The two
//! copies are independently pinned, in their own tests, against values cited from
//! Anderson (ν(1.5) and the §4.14 worked example) and widely tabulated ν values,
//! so agreement between them is evidence rather than a shared assumption — and
//! the tests below additionally pin this copy against the *committed result file*
//! of `bench_prandtl_meyer`, to all the digits that file carries.
//!
//! ## Frame and angle convention
//!
//! Polar angle `φ` about the corner, measured from the **downstream** wall
//! direction, which is the frame the solver runs in (the downstream wall is
//! mesh-aligned). Anderson's Fig. 4.32 measures from the upstream flow
//! direction; the two differ by the turn angle θ:
//!
//! ```text
//!   φ_lead  = μ₁ + θ          φ_trail = μ₂
//! ```

#![allow(dead_code)]

/// `ν(M)`, Anderson Eq. (4.44). Radians.
pub fn nu(m: f64, gamma: f64) -> f64 {
    debug_assert!(m >= 1.0, "nu(M) is defined for M >= 1, got {m}");
    let k = ((gamma + 1.0) / (gamma - 1.0)).sqrt();
    let s = (m * m - 1.0).max(0.0).sqrt();
    k * (s / k).atan() - s.atan()
}

/// Mach angle `μ = arcsin(1/M)`, Anderson Eq. (4.1). Radians.
pub fn mach_angle(m: f64) -> f64 {
    debug_assert!(m >= 1.0, "the Mach angle is defined for M >= 1, got {m}");
    (1.0 / m).asin()
}

/// `ν(M → ∞) = (π/2)(√((γ+1)/(γ−1)) − 1)`; 130.454° at γ = 1.4.
pub fn nu_max(gamma: f64) -> f64 {
    0.5 * std::f64::consts::PI * (((gamma + 1.0) / (gamma - 1.0)).sqrt() - 1.0)
}

/// Invert Eq. (4.44). `ν` is strictly increasing on `M ≥ 1`, so bisection is
/// robust; 200 halvings of `[1, 1e6]` is exact to f64.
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

/// `(p/p₁, ρ/ρ₁, T/T₁)` from `M₁` to `M` at constant `p₀`, `T₀`
/// (Anderson Eqs. (3.28)/(3.30)/(3.31)), which is exact through an isentropic fan.
pub fn isentropic_ratios(m1: f64, m: f64, gamma: f64) -> (f64, f64, f64) {
    let c = 0.5 * (gamma - 1.0);
    let r = (1.0 + c * m1 * m1) / (1.0 + c * m * m);
    (r.powf(gamma / (gamma - 1.0)), r.powf(1.0 / (gamma - 1.0)), r)
}

/// The complete exact fan for one `(M₁, θ)`.
#[derive(Clone, Copy, Debug)]
pub struct Fan {
    pub m1: f64,
    pub theta: f64,
    pub gamma: f64,
    pub nu1: f64,
    pub nu2: f64,
    pub m2: f64,
    pub mu1: f64,
    pub mu2: f64,
    /// Leading characteristic, `μ₁ + θ`.
    pub phi_lead: f64,
    /// Trailing characteristic, `μ₂`.
    pub phi_trail: f64,
    pub p2_over_p1: f64,
    pub rho2_over_rho1: f64,
    pub t2_over_t1: f64,
}

impl Fan {
    pub fn width(&self) -> f64 {
        self.phi_lead - self.phi_trail
    }
    /// `p₁/p₂`: the **expansion strength** this benchmark sweeps on.
    pub fn pressure_ratio(&self) -> f64 {
        1.0 / self.p2_over_p1
    }
}

/// Build the exact fan, or `None` when `θ > ν_max − ν(M₁)` and no steady
/// expansion to a finite pressure exists.
pub fn fan(m1: f64, theta: f64, gamma: f64) -> Option<Fan> {
    if m1 <= 1.0 || theta <= 0.0 {
        return None;
    }
    let nu1 = nu(m1, gamma);
    let nu2 = nu1 + theta;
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

/// Exact state at one polar angle.
#[derive(Clone, Copy, Debug)]
pub struct RayState {
    pub m: f64,
    /// Flow angle in the wall frame: `θ` on the leading characteristic, 0 on the
    /// trailing one.
    pub flow_angle: f64,
    pub p_over_p1: f64,
    pub rho_over_rho1: f64,
    pub t_over_t1: f64,
}

/// Exact state on the ray at polar angle `φ`, for the **whole quarter-plane**:
/// the uniform upstream state above `φ_lead`, the uniform downstream state below
/// `φ_trail`, the self-similar fan between.
///
/// Inside the fan each ray is a Mach line of the local flow, so it is inclined at
/// `μ(M)` to the local flow direction `χ`, and Eq. (4.45) between the leading
/// characteristic and the ray gives `ν(M) = ν(M₁) + (θ − χ)`. Eliminating `χ`,
///
/// ```text
///   φ(M) = θ + ν(M₁) − ν(M) + arcsin(1/M)
/// ```
///
/// which is strictly decreasing in `M`, so bisection on `M ∈ [M₁, M₂]` inverts it.
pub fn state_on_ray(f: &Fan, phi: f64) -> RayState {
    if phi >= f.phi_lead {
        return RayState { m: f.m1, flow_angle: f.theta, p_over_p1: 1.0, rho_over_rho1: 1.0, t_over_t1: 1.0 };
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
    let (mut lo, mut hi) = (f.m1, f.m2);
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
    RayState { m, flow_angle: f.theta - (nu(m, f.gamma) - f.nu1), p_over_p1: p, rho_over_rho1: rho, t_over_t1: t }
}

#[cfg(test)]
mod tests {
    use super::*;
    const G: f64 = 1.4;

    /// ν(1) = 0 (Anderson's integration constant under Eq. (4.44)) and ν is
    /// strictly increasing, which is what makes `m_from_nu` well posed.
    #[test]
    fn nu_zero_at_sonic_and_monotone() {
        assert!(nu(1.0, G).abs() < 1e-15);
        let mut prev = -1.0;
        for i in 0..500 {
            let m = 1.0 + 0.04 * i as f64;
            let v = nu(m, G);
            assert!(v > prev, "nu not increasing at M = {m}");
            prev = v;
        }
        assert!(prev < nu_max(G), "nu must stay under nu_max");
    }

    /// `ν_max(1.4) = 130.45°`, the textbook value.
    #[test]
    fn nu_max_is_the_textbook_value() {
        assert!((nu_max(G).to_degrees() - 130.4541).abs() < 1e-3, "{}", nu_max(G).to_degrees());
    }

    /// ν to 0.01°: ν(1.5) = 11.91° is a value cited from Anderson; ν(2) = 26.38°,
    /// ν(3) = 49.76° and ν(5) = 76.92° are widely tabulated values.
    #[test]
    fn nu_matches_andersons_table() {
        for (m, expect) in [(1.5, 11.91), (2.0, 26.38), (3.0, 49.76), (5.0, 76.92)] {
            let got = nu(m, G).to_degrees();
            assert!((got - expect).abs() < 0.005, "nu({m}) = {got}, table says {expect}");
        }
    }

    /// The §4.14 worked example, p. 172: `M₁ = 1.5` turned through 20° gives
    /// `M₂ = 2.207`, a forward Mach line at 41.81° and a rearward one at 6.95°
    /// **to the upstream flow**. In this module's wall frame those are
    /// `φ_lead = μ₁ + θ` and `φ_trail = μ₂ = 41.81 − 20 + ...`; the check is done
    /// in Anderson's own frame so it compares against the values cited from him.
    #[test]
    fn andersons_worked_example() {
        let f = fan(1.5, 20f64.to_radians(), G).unwrap();
        assert!((f.m2 - 2.207).abs() < 1e-3, "M2 = {}", f.m2);
        // Anderson's forward Mach line angle is μ₁ measured from the upstream
        // flow: 41.81°.
        assert!((f.mu1.to_degrees() - 41.81).abs() < 0.01, "mu1 = {}", f.mu1.to_degrees());
        // His rearward angle, also from the upstream flow, is μ₂ − θ = 6.95°.
        assert!(
            ((f.mu2 - f.theta).to_degrees() - 6.95).abs() < 0.01,
            "mu2 - theta = {}",
            (f.mu2 - f.theta).to_degrees()
        );
    }

    /// Pinned against the **committed** `bench_prandtl_meyer/results/m5_t20.json`
    /// exact block, to all 11 digits that file carries. Two independently written
    /// transcriptions of Anderson §4.14 agreeing to 1e-10 is evidence that
    /// neither has a transcription error; this is the whole reason the duplicate
    /// copy is tolerable.
    #[test]
    fn agrees_with_the_sibling_benchmarks_committed_exact_block() {
        let f = fan(5.0, 20f64.to_radians(), G).unwrap();
        let close = |got: f64, want: f64, tol: f64, what: &str| {
            assert!((got - want).abs() <= tol * want.abs().max(1e-30), "{what}: {got} vs {want}");
        };
        close(f.nu1.to_degrees(), 76.920215509, 1e-10, "nu1_deg");
        close(f.nu2.to_degrees(), 96.920215509, 1e-10, "nu2_deg");
        close(f.m2, 8.3263154684, 1e-10, "m2");
        close(f.p2_over_p1, 0.041773460463, 1e-10, "p2_over_p1");
        close(f.rho2_over_rho1, 0.10349727019, 1e-10, "rho2_over_rho1");
        close(f.t2_over_t1, 0.40361895909, 1e-10, "t2_over_t1");
        close(f.mu1.to_degrees(), 11.536959033, 1e-10, "mu1_deg");
        close(f.mu2.to_degrees(), 6.8979398301, 1e-10, "mu2_deg");
        close(f.width().to_degrees(), 24.639019203, 1e-10, "fan_width_deg");
        // ... and the expansion strength this benchmark sweeps on, against the
        // value that file carries DIRECTLY rather than against the reciprocal of
        // its `p2_over_p1`. Both are committed; the reciprocal is the wrong one
        // to use, because `p2_over_p1` is stored rounded to 11 significant
        // figures and 1/x amplifies that rounding by 1/x = 23.9 -- to 1.0e-11
        // relative, which is a rounding artefact of the sibling's JSON and not a
        // disagreement between the two transcriptions. Pinned at the same 1e-10
        // as every other field here.
        close(f.pressure_ratio(), 23.938644032, 1e-10, "p1/p2");
    }

    /// `state_on_ray` is continuous with the two uniform states it joins, and
    /// monotone in between — the property the L1 reduction relies on.
    #[test]
    fn ray_state_joins_the_two_uniform_states_monotonically() {
        let f = fan(5.0, 20f64.to_radians(), G).unwrap();
        let lead = state_on_ray(&f, f.phi_lead - 1e-12);
        assert!((lead.m - f.m1).abs() < 1e-6, "{}", lead.m);
        assert!((lead.p_over_p1 - 1.0).abs() < 1e-6);
        let trail = state_on_ray(&f, f.phi_trail + 1e-12);
        assert!((trail.m - f.m2).abs() < 1e-6, "{}", trail.m);
        assert!((trail.p_over_p1 - f.p2_over_p1).abs() < 1e-8);
        let mut prev = 0.0;
        for i in 0..=200 {
            let phi = f.phi_trail + f.width() * i as f64 / 200.0;
            let s = state_on_ray(&f, phi);
            assert!(s.p_over_p1 > prev, "p not increasing with phi at {phi}");
            prev = s.p_over_p1;
            // This is an EXPANSION, so M grows through the fan: `m2` (8.33 at
            // the ladder's failure point) is the LARGER bound and `m1` (5) the
            // smaller. `phi_trail` is the downstream, low-pressure,
            // high-Mach edge -- which is why `p_over_p1` increases with `phi`
            // just above -- so M decreases with `phi` from `m2` down to `m1`.
            assert!(
                s.m >= f.m1 - 1e-9 && s.m <= f.m2 + 1e-9,
                "M = {} outside [{}, {}] at phi = {phi}",
                s.m,
                f.m1,
                f.m2
            );
            assert!(s.flow_angle >= -1e-9 && s.flow_angle <= f.theta + 1e-9);
        }
    }

    /// The strengths this benchmark sweeps, as pressure ratios, so the ladder's
    /// claim to pass *through* the recorded failure point is checkable without
    /// running anything.
    #[test]
    fn the_sweep_ladder_brackets_the_recorded_failure() {
        let at = |m1: f64, deg: f64| fan(m1, deg.to_radians(), G).unwrap().pressure_ratio();
        let p_fail = at(5.0, 20.0);
        assert!((p_fail - 23.939).abs() < 0.01, "recorded failure point p1/p2 = {p_fail}");
        // Strictly below it:
        assert!(at(5.0, 10.0) < p_fail && at(3.0, 20.0) < p_fail && at(5.0, 15.0) < p_fail);
        // Strictly past it:
        assert!(at(5.0, 25.0) > p_fail && at(5.0, 30.0) > p_fail && at(8.0, 20.0) > p_fail);
    }
}
