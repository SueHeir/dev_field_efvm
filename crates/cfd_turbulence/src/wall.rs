//! Near-wall treatments for Menter $k$–$\omega$ SST:
//!
//! 1. [`WallTreatment::IntegrateToWall`] (default, $y^+ \sim 1$):
//!    Menter (1994, Eq. A12) / NASA TMR low-Re boundary condition:
//!    $$k_w = 0, \qquad \omega_w = \frac{60\,\nu_w}{\beta_1 (\Delta d_1)^2}, \qquad \mu_{t,w} = 0.$$
//! 2. [`WallTreatment::WallFunction`] (documented automatic / blended wall function):
//!    Combines Spalding's (1961) single-formula law of the wall (smooth across
//!    viscous sublayer, buffer layer, and log layer) with Menter & Esch (2001)
//!    automatic $\omega$ blending:
//!    - Friction velocity $u_\tau$ is obtained by Newton iteration on Spalding's
//!      equation:
//!      $$y^+ = u^+ + e^{-\kappa B}\left[e^{\kappa u^+} - 1 - \kappa u^+ - \frac{(\kappa u^+)^2}{2} - \frac{(\kappa u^+)^3}{6}\right]$$
//!      with $\kappa = 0.41$, $B = 5.0$ (matching White 2006 / NASA TMR law-of-the-wall),
//!      given $Re_y = \rho_1 U_{t,1} d_1 / \mu_1 = u^+ y^+$.
//!    - Effective wall viscosity for the momentum viscous flux:
//!      $$\mu_{\text{eff},w} = \frac{\tau_w d_1}{U_{t,1}} = \mu_1 \frac{y^+}{u^+}.$$
//!    - First-cell $\omega_1$ blends the viscous and log-layer asymptotes
//!      (Menter & Esch 2001):
//!      $$\omega_{\text{vis}} = \frac{6 \nu_1}{\beta_1 d_1^2}, \qquad \omega_{\text{log}} = \frac{u_\tau}{\sqrt{\beta^*} \kappa d_1}, \qquad \omega_1 = \sqrt{\omega_{\text{vis}}^2 + \omega_{\text{log}}^2}.$$
//!    - Zero wall-normal flux for $k$ ($\partial k/\partial n|_w = 0$) and blended
//!      log-layer production $P_{k,1} = \tau_w \frac{u_\tau}{\kappa d_1}$ when $y^+ > 11.25$.
//!
//! # References
//! - Menter, F. R. (1994), *AIAA J.* 32(8):1598–1605.
//! - Menter, F. R., and Esch, T. (2001), "Elements of Industrial Heat Transfer
//!   Predictions," *16th Brazilian Congress of Mechanical Engineering (COBEM)*.
//! - Spalding, D. B. (1961), "A Single Formula for the Law of the Wall,"
//!   *J. Appl. Mech.* 28(3):455–458.

/// Near-wall treatment policy for the SST plugin.
#[derive(Clone, Copy, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum WallTreatment {
    /// Resolve the viscous sublayer ($y^+ \sim 1$):
    /// $k_w = 0$, $\omega_w = 60 \nu_w / (\beta_1 d_1^2)$, $\mu_{t,w} = 0$.
    #[default]
    IntegrateToWall,
    /// Automatic $y^+$-insensitive wall function (Spalding 1961 + Menter & Esch 2001).
    /// Suitable for both log-layer grids ($30 \lesssim y^+ \lesssim 300$) and
    /// fine grids ($y^+ \lesssim 1$, where it smoothly recovers the viscous sublayer).
    WallFunction {
        /// Log-law additive constant $B$ (default `5.0`).
        b_log: f64,
    },
}

impl WallTreatment {
    /// Standard automatic wall function with $B = 5.0$ ($\kappa = 0.41$).
    pub const fn standard_wall_function() -> Self {
        Self::WallFunction { b_log: 5.0 }
    }
}

/// Menter (1994) / NASA TMR wall boundary value for $\omega$:
/// $\omega_w = 60 \nu_w / (\beta_1 d_1^2)$.
#[inline]
pub fn omega_wall_menter(nu_wall: f64, d1: f64, beta1: f64) -> f64 {
    60.0 * nu_wall.max(1e-30) / (beta1 * d1.max(1e-30).powi(2))
}

/// Solve Spalding's (1961) law of the wall for `(u_plus, y_plus)` given
/// `re_y = rho * U_tan * d1 / mu = u_plus * y_plus`.
///
/// Exact to $< 10^{-12}$ across $Re_y \in [0, 10^8]$ ($y^+ \in [0, 10^6]$).
pub fn spalding_u_plus(re_y: f64, kappa: f64, b_log: f64) -> (f64, f64) {
    if !(re_y > 0.0) || !re_y.is_finite() {
        return (0.0, 0.0);
    }
    // Deep viscous sublayer: u+ = y+ = sqrt(Re_y).
    if re_y < 1e-4 {
        let u_p = re_y.sqrt();
        return (u_p, u_p);
    }

    let exp_m_kb = (-kappa * b_log).exp();

    // Initial guess: min of viscous sublayer sqrt(Re_y) and log-law approximation.
    let u_vis = re_y.sqrt();
    let u_log = ((re_y.max(1.0)).ln() / kappa + b_log).max(1.0);
    let mut u_p = u_vis.min(u_log).max(1e-6);

    // Solve f(u+) = u+ * y+(u+) - Re_y = 0 via safeguarded Newton iteration.
    for _ in 0..30 {
        let ku = kappa * u_p;
        // Guard against overflow in exp(ku) for extreme initial guesses.
        if ku > 50.0 {
            u_p = 45.0 / kappa;
            continue;
        }
        let eku = ku.exp();
        let poly = 1.0 + ku + 0.5 * ku * ku + (1.0 / 6.0) * ku * ku * ku;
        let y_p = u_p + exp_m_kb * (eku - poly);
        let dy_du = 1.0 + exp_m_kb * kappa * (eku - 1.0 - ku - 0.5 * ku * ku);

        let f = u_p * y_p - re_y;
        let df = y_p + u_p * dy_du;
        let step = f / df;
        u_p = (u_p - step).max(1e-12);
        if step.abs() <= 1e-12 * u_p {
            break;
        }
    }

    let ku = kappa * u_p;
    let eku = ku.exp();
    let poly = 1.0 + ku + 0.5 * ku * ku + (1.0 / 6.0) * ku * ku * ku;
    let y_p = u_p + exp_m_kb * (eku - poly);
    (u_p, y_p)
}

/// Output of the automatic wall-function evaluation at a first-off-wall cell.
#[derive(Clone, Copy, Debug)]
pub struct WallFunctionResult {
    pub u_tau: f64,
    pub y_plus: f64,
    pub u_plus: f64,
    pub tau_w: f64,
    /// Effective wall dynamic viscosity $\mu_{\text{eff},w} = \tau_w d_1 / U_{t,1}$.
    pub mu_eff_wall: f64,
    /// Prescribed first-cell $\omega_1 = \sqrt{\omega_{\text{vis}}^2 + \omega_{\text{log}}^2}$.
    pub omega_cell: f64,
    /// Blended wall-cell turbulent kinetic energy production $P_{k,1}$.
    pub p_k_wall: f64,
}

/// Evaluate the automatic Spalding + Menter–Esch wall function for a first-off-wall cell.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_wall_function(
    rho: f64,
    u_tan: f64,
    mu: f64,
    d1: f64,
    beta1: f64,
    beta_star: f64,
    kappa: f64,
    b_log: f64,
) -> WallFunctionResult {
    let rho = rho.max(1e-30);
    let mu = mu.max(1e-30);
    let nu = mu / rho;
    let d1 = d1.max(1e-30);
    let u_mag = u_tan.abs();

    let omega_vis = 6.0 * nu / (beta1 * d1 * d1);

    if u_mag <= 1e-15 {
        return WallFunctionResult {
            u_tau: 0.0,
            y_plus: 0.0,
            u_plus: 0.0,
            tau_w: 0.0,
            mu_eff_wall: mu,
            omega_cell: omega_vis,
            p_k_wall: 0.0,
        };
    }

    let re_y = rho * u_mag * d1 / mu;
    let (u_plus, y_plus) = spalding_u_plus(re_y, kappa, b_log);
    let u_tau = u_mag / u_plus.max(1e-30);
    let tau_w = rho * u_tau * u_tau;
    let mu_eff_wall = (mu * (y_plus / u_plus.max(1e-30))).max(mu);

    let omega_log = u_tau / (beta_star.sqrt() * kappa * d1);
    let omega_cell = (omega_vis * omega_vis + omega_log * omega_log).sqrt();

    // Smooth blend from 0 in viscous sublayer to tau_w * u_tau / (kappa * d1) in log layer.
    // Standard tanh switch centered around y+ = 11.25.
    let blend = 0.5 * (1.0 + ((y_plus - 11.25) / 3.0).tanh());
    let p_k_wall = blend * tau_w * u_tau / (kappa * d1);

    WallFunctionResult {
        u_tau,
        y_plus,
        u_plus,
        tau_w,
        mu_eff_wall,
        omega_cell,
        p_k_wall,
    }
}
