//! **Exact compressible-flow relations**: normal shocks (Rankine–Hugoniot), the
//! Rayleigh pitot formula, and the post-shock state behind a shock moving into
//! still gas.
//!
//! # Why these live here
//!
//! They are closed-form algebra in `(M, γ)` with no mesh, no state vector and
//! no numerics — the same layer as [`crate::IdealGas`] itself. Before this
//! module they existed as four near-identical private copies across the
//! examples tree (`bench_carbuncle/cylinder_carbuncle.rs`,
//! `bench_carbuncle/quirk_duct.rs`, `bench_local_time_stepping/main.rs`,
//! `bench_ausm_plus_up/standoff_subcell.rs`), each one a hand-typed
//! transcription of the same equations, which is exactly the shape of a defect
//! that gets fixed in one place and left in three.
//!
//! # Primary source
//!
//! Ames Research Staff, **NACA Report 1135**, *Equations, Tables, and Charts for
//! Compressible Flow* (1953) — the standard reference, public domain, obtained
//! in full for this work from NTRS (citation 19930091059). Equation numbers
//! below are that report's:
//!
//! | this module | NACA 1135 |
//! |---|---|
//! | [`normal_shock_p_ratio`]   | eq. (93),  `p₂/p₁` |
//! | [`normal_shock_rho_ratio`] | eq. (94),  `ρ₂/ρ₁` |
//! | [`normal_shock_t_ratio`]   | eq. (95),  `T₂/T₁` |
//! | [`normal_shock_m2`]        | eq. (96),  `M₂`    |
//! | [`normal_shock_pt_ratio`]  | eq. (99),  `pₜ₂/pₜ₁` |
//! | [`pitot_over_pinf`]        | eq. (100), `pₜ₂/p₁` — the **Rayleigh pitot formula** |
//! | [`MovingShock`]            | §"shock moving into still air", the same jump in the shock-fixed frame |
//!
//! Report 1135's §"Normal shock waves" also states the standing permission the
//! oblique-shock cases rely on: *"Although these values are for normal shock
//! waves, the values of `p₂/p₁`, `ρ₂/ρ₁`, `T₂/T₁`, and `pₜ₂/pₜ₁` may also be
//! used for oblique shock waves, provided `M₁ sin θ` is used instead of `M₁` in
//! the first column."* That is why `bench_oblique_shock` and
//! `bench_local_time_stepping` can call these functions with `M sin β`.
//!
//! **Honest limit of the primary-source pin.** Report 1135's Table II *is* the
//! tabulated source for these relations, and the scan obtained here extracts
//! cleanly for the `M₁ = 2.00` row — ten columns, three of which
//! (`M*`, the Prandtl–Meyer angle `ν`, the Mach angle `μ`) are isentropic
//! quantities independent of everything in this module, and so authenticate the
//! row. The higher-Mach pages of the same scan do **not** OCR reliably (columns
//! interleave and digits corrupt), and those pages were not read as images, so no
//! second tabulated row could be read. [`tests`] therefore pins every relation
//! against the `M₁ = 2.00` row to all printed digits, and covers the rest of the
//! Mach range with the *analytic* limits and cross-relations the report also
//! states (the sonic point, the strong-shock asymptotes, and the identity
//! `pₜ₂/p₁ = (pₜ₂/pₜ₁)·(pₜ₁/p₁)`), which is a weaker but non-circular check.
//! Reading more of Table II is a worthwhile follow-up.

/// Static pressure ratio `p₂/p₁` across a normal shock at upstream Mach number
/// `m` — NACA 1135 eq. (93).
///
/// Also the oblique-shock pressure ratio when called with `M₁ sin β`.
#[inline]
pub fn normal_shock_p_ratio(m: f64, g: f64) -> f64 {
    (2.0 * g * m * m - (g - 1.0)) / (g + 1.0)
}

/// Static density ratio `ρ₂/ρ₁` across a normal shock — NACA 1135 eq. (94).
///
/// Bounded above by `(γ+1)/(γ−1)` (6 for air), the strong-shock limit.
#[inline]
pub fn normal_shock_rho_ratio(m: f64, g: f64) -> f64 {
    ((g + 1.0) * m * m) / ((g - 1.0) * m * m + 2.0)
}

/// Static temperature ratio `T₂/T₁` across a normal shock — NACA 1135 eq. (95),
/// transcribed in the report's own grouped form
///
/// ```text
///     T₂/T₁ = [2γM² − (γ−1)] [(γ−1)M² + 2] / [(γ+1)² M²]
/// ```
///
/// rather than as `(p₂/p₁)/(ρ₂/ρ₁)`, so it is an independent transcription of a
/// third equation. The two agree to round-off
/// (`tests::temperature_ratio_is_the_pressure_over_density_ratio`).
#[inline]
pub fn normal_shock_t_ratio(m: f64, g: f64) -> f64 {
    let m2 = m * m;
    ((2.0 * g * m2 - (g - 1.0)) * ((g - 1.0) * m2 + 2.0)) / ((g + 1.0) * (g + 1.0) * m2)
}

/// Downstream Mach number `M₂` behind a normal shock — NACA 1135 eq. (96).
///
/// Tends to `sqrt((γ−1)/(2γ))` (0.37796 for air) as `M₁ → ∞`.
#[inline]
pub fn normal_shock_m2(m: f64, g: f64) -> f64 {
    let m2 = m * m;
    (((g - 1.0) * m2 + 2.0) / (2.0 * g * m2 - (g - 1.0))).sqrt()
}

/// Total-pressure ratio `pₜ₂/pₜ₁` across a normal shock — NACA 1135 eq. (99).
/// The shock's entropy rise, read as a stagnation-pressure loss.
#[inline]
pub fn normal_shock_pt_ratio(m: f64, g: f64) -> f64 {
    let m2 = m * m;
    let a = ((g + 1.0) * m2 / 2.0) / (1.0 + (g - 1.0) / 2.0 * m2);
    let b = normal_shock_p_ratio(m, g);
    a.powf(g / (g - 1.0)) * b.powf(-1.0 / (g - 1.0))
}

/// **Rayleigh pitot formula**: total pressure behind a normal shock at `M`,
/// normalised by the *freestream static* pressure — `pₜ₂/p₁`, NACA 1135
/// eq. (100).
///
/// Physically, the pressure a pitot probe reads in supersonic flow: the flow is
/// processed by the bow shock standing ahead of the probe and then brought
/// isentropically to rest. It is the natural normalisation for a stagnation-line
/// pressure, which is why `bench_carbuncle`'s cylinder arm scores its
/// carbuncle-spike amplitude against it.
///
/// Written in the report's own grouped form rather than as
/// `normal_shock_pt_ratio(m, g) * (1 + (γ−1)/2 M²)^(γ/(γ−1))`; the two agree
/// (checked in [`tests::pitot_equals_total_pressure_loss_times_isentropic_rise`]).
#[inline]
pub fn pitot_over_pinf(m: f64, g: f64) -> f64 {
    let m2 = m * m;
    let a = ((g + 1.0) * (g + 1.0) * m2) / (4.0 * g * m2 - 2.0 * (g - 1.0));
    let b = (1.0 - g + 2.0 * g * m2) / (g + 1.0);
    a.powf(g / (g - 1.0)) * b
}

/// Isentropic stagnation-to-static pressure ratio `pₜ/p` at Mach `m` —
/// NACA 1135 eq. (44). Valid on either side of a shock, but not across one.
#[inline]
pub fn isentropic_pt_over_p(m: f64, g: f64) -> f64 {
    (1.0 + (g - 1.0) / 2.0 * m * m).powf(g / (g - 1.0))
}

/// The state **behind a plane shock of Mach number `ms` propagating into still
/// gas** — the initial condition of every shock-tube and shock-duct problem.
///
/// This is the same Rankine–Hugoniot jump as the functions above, written in
/// the laboratory frame: the gas ahead is at rest, so the gas behind acquires
/// the induced velocity `u₂ = 2/(γ+1) (Ms − 1/Ms) a₁` (NACA 1135's
/// shock-moving-into-still-air form). Constructed as a struct rather than a
/// tuple-returning function because a caller that mixes up `p2` and `rho2` gets
/// a compile error instead of a plausible-looking wrong shock.
///
/// ```
/// use field_efvm_eos::gasdynamics::MovingShock;
/// // Quirk's Ms = 6 duct, scaled so a₁ = 1.
/// let s = MovingShock::into_still_gas(6.0, 1.4, 1.4, 1.0);
/// assert!((s.a1 - 1.0).abs() < 1e-15);
/// // The post-shock flow is supersonic relative to the (fixed) inflow plane,
/// // which is what makes a hard inflow BC characteristically correct there.
/// assert!(s.u2 / s.a2 > 1.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MovingShock {
    /// Shock Mach number `Ms`, relative to the gas ahead.
    pub ms: f64,
    /// Ratio of specific heats.
    pub gamma: f64,
    /// Density ahead of the shock (gas at rest).
    pub rho1: f64,
    /// Pressure ahead of the shock.
    pub p1: f64,
    /// Sound speed ahead of the shock.
    pub a1: f64,
    /// Density behind the shock.
    pub rho2: f64,
    /// Pressure behind the shock.
    pub p2: f64,
    /// Induced (laboratory-frame) velocity behind the shock, in the direction
    /// the shock travels.
    pub u2: f64,
    /// Sound speed behind the shock.
    pub a2: f64,
}

impl MovingShock {
    /// Build the jump from the shock Mach number and the quiescent state ahead.
    pub fn into_still_gas(ms: f64, gamma: f64, rho1: f64, p1: f64) -> Self {
        let a1 = (gamma * p1 / rho1).sqrt();
        let rho2 = rho1 * normal_shock_rho_ratio(ms, gamma);
        let p2 = p1 * normal_shock_p_ratio(ms, gamma);
        let u2 = (2.0 / (gamma + 1.0)) * (ms - 1.0 / ms) * a1;
        let a2 = (gamma * p2 / rho2).sqrt();
        Self { ms, gamma, rho1, p1, a1, rho2, p2, u2, a2 }
    }

    /// The shock's own propagation speed in the laboratory frame, `W = Ms·a₁`.
    #[inline]
    pub fn speed(&self) -> f64 {
        self.ms * self.a1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: f64 = 1.4;

    /// **The primary-source pin.** NACA Report 1135, Table II (`γ = 7/5`), the
    /// `M₁ = 2.00` row, as printed:
    ///
    /// ```text
    ///  A/A*     M*       ν        μ       M₂     p₂/p₁  ρ₂/ρ₁  T₂/T₁  pₜ₂/pₜ₁  p₁/pₜ₂
    ///  1.688  1.63299  26.380   30.00   .5774   4.500  2.667  1.688   .7209   .1773
    /// ```
    ///
    /// Three of those columns are isentropic quantities that nothing in this
    /// module computes, and they identify the row beyond doubt: `μ = 30.00°` is
    /// `arcsin(1/2)` exactly, `ν = 26.380°` is the Prandtl–Meyer angle at
    /// `M = 2`, and `M* = 1.63299` is `M√((γ+1)/(2+(γ−1)M²))` at `M = 2`. The
    /// remaining six are what this test checks, each to every printed digit.
    /// `got` agrees with a value printed to `d` decimal places iff it is within
    /// half a unit in the last printed place. That is what "agrees to all
    /// printed digits" means, and it is the right comparison for a 1953 table —
    /// string equality on a formatted f64 is not, because it fails at a decimal
    /// tie: `T₂/T₁` at `M = 2` is exactly `27/16 = 1.6875`, which NACA 1135
    /// prints (rounding half up) as `1.688`, while Rust's `{:.3}` on the
    /// one-ulp-low f64 gives `1.687`.
    ///
    /// The `1 + 1e-9` is for that same tie and nothing else: `1.6875` sits
    /// *exactly* half a printed unit from `1.688`, and `1.688` is itself not
    /// representable, so the bare `<=` misses by 6e-17. The slack is twelve
    /// orders of magnitude below the quantity being checked and cannot hide a
    /// transcription error, which would be at least one printed unit.
    #[track_caller]
    fn agrees_to_printed(label: &str, got: f64, printed: f64, d: i32) {
        let half = 0.5 * 10f64.powi(-d);
        assert!(
            (got - printed).abs() <= half * (1.0 + 1e-9),
            "{label}: computed {got:.12} is not within {half} of NACA 1135's \
             printed {printed} (off by {:e})",
            (got - printed).abs()
        );
    }

    /// **The primary-source pin.** NACA Report 1135, Table II (`γ = 7/5`), the
    /// `M₁ = 2.00` row, as printed:
    ///
    /// ```text
    ///  A/A*     M*       ν        μ       M₂     p₂/p₁  ρ₂/ρ₁  T₂/T₁  pₜ₂/pₜ₁  p₁/pₜ₂
    ///  1.688  1.63299  26.380   30.00   .5774   4.500  2.667  1.688   .7209   .1773
    /// ```
    ///
    /// Three of those columns are isentropic quantities that nothing in this
    /// module computes, and they identify the row beyond doubt: `μ = 30.00°` is
    /// `arcsin(1/2)` exactly, `ν = 26.380°` is the Prandtl–Meyer angle at
    /// `M = 2`, and `M* = 1.63299` is `M√((γ+1)/(2+(γ−1)M²))` at `M = 2`. The
    /// remaining six are what this test checks, each to every printed digit.
    #[test]
    fn naca1135_table_ii_row_m1_equals_2() {
        let m = 2.0;
        // ── Row identification, from columns this module does not produce ──
        agrees_to_printed("μ [deg]", (1.0f64 / m).asin().to_degrees(), 30.00, 2);
        let m_star = m * ((G + 1.0) / (2.0 + (G - 1.0) * m * m)).sqrt();
        agrees_to_printed("M*", m_star, 1.63299, 5);
        // Prandtl–Meyer angle, NACA 1135 eq. (171).
        let b = ((G + 1.0) / (G - 1.0)).sqrt();
        let nu = (b * (((m * m - 1.0) / (b * b)).sqrt()).atan()
            - ((m * m - 1.0).sqrt()).atan())
        .to_degrees();
        agrees_to_printed("ν [deg]", nu, 26.380, 3);

        // ── The normal-shock columns ──
        agrees_to_printed("M₂", normal_shock_m2(m, G), 0.5774, 4);
        agrees_to_printed("p₂/p₁", normal_shock_p_ratio(m, G), 4.500, 3);
        agrees_to_printed("ρ₂/ρ₁", normal_shock_rho_ratio(m, G), 2.667, 3);
        agrees_to_printed("T₂/T₁", normal_shock_t_ratio(m, G), 1.688, 3);
        agrees_to_printed("pₜ₂/pₜ₁", normal_shock_pt_ratio(m, G), 0.7209, 4);
        // p₁/pₜ₂ is the reciprocal of the Rayleigh pitot ratio.
        agrees_to_printed("p₁/pₜ₂", 1.0 / pitot_over_pinf(m, G), 0.1773, 4);
        // A/A*, the isentropic area ratio — NACA 1135 eq. (80). Not produced by
        // this module either; checked so the whole printed row is accounted for.
        let area = (1.0 / m) * ((2.0 + (G - 1.0) * m * m) / (G + 1.0)).powf(
            (G + 1.0) / (2.0 * (G - 1.0)),
        );
        agrees_to_printed("A/A*", area, 1.688, 3);
    }

    /// The two routes to `T₂/T₁` — eq. (95) directly, and `(p₂/p₁)/(ρ₂/ρ₁)` —
    /// agree. Three separately transcribed equations, one answer.
    #[test]
    fn temperature_ratio_is_the_pressure_over_density_ratio() {
        for m in [1.0f64, 1.5, 2.0, 6.0, 10.0, 20.0, 100.0] {
            for g in [1.4f64, 1.667, 1.3] {
                let a = normal_shock_t_ratio(m, g);
                let b = normal_shock_p_ratio(m, g) / normal_shock_rho_ratio(m, g);
                let rel = (a - b).abs() / a;
                assert!(rel < 1e-14, "M={m} γ={g}: {a} vs {b} (rel {rel:e})");
            }
        }
    }

    /// At `M = 1` a shock is vanishingly weak: every static ratio is 1, `M₂ = 1`,
    /// there is no total-pressure loss, and the pitot reading degenerates to the
    /// isentropic stagnation ratio `(1+(γ−1)/2)^(γ/(γ−1))` = `1.2^3.5`. The
    /// last identity is a *continuity* constraint across the sonic point and
    /// ties the Rayleigh formula to NACA 1135 eq. (44), which this module
    /// transcribes separately.
    #[test]
    fn sonic_point_is_the_isentropic_limit() {
        for (name, got) in [
            ("p₂/p₁", normal_shock_p_ratio(1.0, G)),
            ("ρ₂/ρ₁", normal_shock_rho_ratio(1.0, G)),
            ("T₂/T₁", normal_shock_t_ratio(1.0, G)),
            ("M₂", normal_shock_m2(1.0, G)),
            ("pₜ₂/pₜ₁", normal_shock_pt_ratio(1.0, G)),
        ] {
            assert!((got - 1.0).abs() < 1e-12, "{name} = {got}, want 1");
        }
        let want = 1.2f64.powf(3.5);
        let got = pitot_over_pinf(1.0, G);
        assert!((got - want).abs() < 1e-12, "pitot {got} vs isentropic {want}");
        assert!((isentropic_pt_over_p(1.0, G) - want).abs() < 1e-14);
    }

    /// The strong-shock asymptotes NACA 1135 states: `ρ₂/ρ₁ → (γ+1)/(γ−1)`,
    /// `M₂ → sqrt((γ−1)/(2γ))`, and `p₂/p₁` grows as `2γM²/(γ+1)`.
    #[test]
    fn strong_shock_limits() {
        let rho_ceiling = (G + 1.0) / (G - 1.0);
        let m2_floor = ((G - 1.0) / (2.0 * G)).sqrt();
        let mut last_rho = 0.0;
        for m in [2.0f64, 5.0, 10.0, 20.0, 100.0, 1e4] {
            let r = normal_shock_rho_ratio(m, G);
            assert!(r < rho_ceiling, "ρ ratio {r} at M={m} exceeds {rho_ceiling}");
            assert!(r > last_rho, "ρ ratio not monotone in M at M={m}");
            last_rho = r;
            let m2 = normal_shock_m2(m, G);
            assert!(m2 > m2_floor, "M₂ {m2} at M={m} below the floor {m2_floor}");
            // p₂/p₁ against its leading-order form, which it approaches from below.
            let lead = 2.0 * G * m * m / (G + 1.0);
            let p = normal_shock_p_ratio(m, G);
            assert!(p < lead && p / lead > 1.0 - 1.0 / (m * m), "p ratio {p} vs {lead}");
        }
        assert!((normal_shock_rho_ratio(1e8, G) - rho_ceiling).abs() < 1e-8);
        assert!((normal_shock_m2(1e8, G) - m2_floor).abs() < 1e-8);
    }

    /// The Rayleigh pitot ratio is the total-pressure loss across the shock
    /// times the isentropic stagnation rise of the freestream:
    /// `pₜ₂/p₁ = (pₜ₂/pₜ₁)·(pₜ₁/p₁)`. The three functions are transcribed from
    /// three different NACA 1135 equations — (100), (99) and (44) — and are
    /// grouped differently, so their agreement is a transcription check rather
    /// than an algebraic identity of one expression.
    #[test]
    fn pitot_equals_total_pressure_loss_times_isentropic_rise() {
        for m in [1.0f64, 1.5, 2.0, 3.0, 6.0, 10.0, 20.0] {
            for g in [1.4f64, 1.667, 1.3, 1.2] {
                let got = pitot_over_pinf(m, g);
                let want = normal_shock_pt_ratio(m, g) * isentropic_pt_over_p(m, g);
                let rel = (got - want).abs() / want;
                assert!(rel < 1e-12, "M={m} γ={g}: {got} vs {want} (rel {rel:e})");
            }
        }
    }

    /// The downstream Mach number closes the loop: the static ratios evaluated
    /// at `M₁` must reproduce `M₂` through `M₂ = u₂/a₂`, with `u₂` and `a₂`
    /// obtained from mass conservation and the state ratios. Independent of
    /// eq. (96), which `normal_shock_m2` transcribes directly.
    #[test]
    fn downstream_mach_is_consistent_with_the_static_ratios() {
        for m in [1.2f64, 2.0, 4.0, 6.0, 10.0, 20.0] {
            for g in [1.4f64, 1.667, 1.3] {
                // Shock-fixed frame: u₁ = M₁ a₁; mass gives u₂ = u₁ ρ₁/ρ₂.
                let (a1, u1) = (1.0, m);
                let u2 = u1 / normal_shock_rho_ratio(m, g);
                let a2 = a1 * normal_shock_t_ratio(m, g).sqrt();
                let got = u2 / a2;
                let want = normal_shock_m2(m, g);
                let rel = (got - want).abs() / want;
                assert!(rel < 1e-12, "M={m} γ={g}: {got} vs {want} (rel {rel:e})");
            }
        }
    }

    /// [`MovingShock`] is the same jump as the static relations, seen from the
    /// laboratory frame. Transforming back into the shock-fixed frame must
    /// recover `M₁ = Ms` and `M₂ = normal_shock_m2(Ms)`, and the jump must
    /// conserve mass, momentum and energy flux in that frame.
    #[test]
    fn moving_shock_is_the_normal_shock_in_the_lab_frame() {
        for ms in [1.5f64, 2.0, 6.0, 10.0] {
            let g = 1.4;
            let s = MovingShock::into_still_gas(ms, g, 1.225, 101_325.0);
            let w = s.speed();
            // Shock-fixed normal velocities: ahead, the gas streams in at W;
            // behind, at W − u₂.
            let (un1, un2) = (w, w - s.u2);
            assert!((un1 / s.a1 - ms).abs() < 1e-12, "upstream Mach");
            let m2 = un2 / s.a2;
            let want = normal_shock_m2(ms, g);
            assert!((m2 - want).abs() < 1e-12, "downstream Mach {m2} vs {want}");
            assert!(m2 < 1.0, "post-shock flow must be subsonic in the shock frame");
            // Conservation across the jump.
            let mass = (s.rho1 * un1, s.rho2 * un2);
            let mom = (
                s.rho1 * un1 * un1 + s.p1,
                s.rho2 * un2 * un2 + s.p2,
            );
            let h = |p: f64, rho: f64, un: f64| g / (g - 1.0) * p / rho + 0.5 * un * un;
            let energy = (
                s.rho1 * un1 * h(s.p1, s.rho1, un1),
                s.rho2 * un2 * h(s.p2, s.rho2, un2),
            );
            for (name, (a, b)) in [("mass", mass), ("momentum", mom), ("energy", energy)] {
                let rel = (a - b).abs() / a.abs().max(b.abs());
                assert!(rel < 1e-12, "Ms={ms}: {name} flux {a:e} vs {b:e} (rel {rel:e})");
            }
        }
    }

    /// Quirk's duct scaling, as `examples/bench_carbuncle/quirk_duct.rs` sets
    /// it up: `γ = 1.4`, `ρ₁ = γ`, `p₁ = 1` so that `a₁ = 1` exactly and the
    /// shock speed is `Ms` in cells per unit time.
    #[test]
    fn quirk_duct_scaling_gives_unit_sound_speed() {
        let g = 1.4;
        let s = MovingShock::into_still_gas(6.0, g, g, 1.0);
        assert_eq!(s.a1, 1.0);
        assert_eq!(s.speed(), 6.0);
        // The post-shock state the duct's supersonic inflow BC is built from.
        assert!(s.u2 / s.a2 > 1.0, "M₂ (lab frame) = {}", s.u2 / s.a2);
        // And it is the Rankine–Hugoniot jump, not something else.
        assert_eq!(s.rho2, g * normal_shock_rho_ratio(6.0, g));
        assert_eq!(s.p2, normal_shock_p_ratio(6.0, g));
    }
}
