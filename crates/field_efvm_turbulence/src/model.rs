//! Pure point-wise algebra for the Menter $k$–$\omega$ SST turbulence model.
//!
//! # Primary References
//!
//! 1. **Menter, F. R. (1994)**, "Two-Equation Eddy-Viscosity Turbulence Models
//!    for Engineering Applications," *AIAA Journal*, Vol. 32, No. 8, pp.
//!    1598–1605. DOI: `10.2514/3.12149`.
//! 2. **Menter, F. R. (1992)**, "Improved Two-Equation $k$-$\omega$ Turbulence
//!    Models for Aerodynamic Flows," *NASA TM 103975*, October 1992.
//! 3. **Menter, F. R. (1993)**, "Zonal Two Equation $k$-$\omega$ Turbulence
//!    Models for Aerodynamic Flows," *AIAA Paper 93-2906*, July 1993.
//! 4. **Menter, F. R., Kuntz, M., and Langtry, R. (2003)**, "Ten Years of
//!    Industrial Experience with the SST Turbulence Model," *Turbulence, Heat
//!    and Mass Transfer 4*, Begell House, pp. 625–632.
//! 5. **NASA Langley Turbulence Modeling Resource (TMR)**, "The Menter Shear
//!    Stress Transport Turbulence Model,"
//!    `https://tmbwg.github.io/turbmodels/sst.html` (formerly
//!    `turbmodels.larc.nasa.gov/sst.html`).
//! 6. **Wilcox, D. C. (1992)**, "Dilatation-Dissipation Corrections for
//!    Advanced Turbulence Models," *AIAA Journal*, Vol. 30, No. 11, pp.
//!    2639–2646 (optional compressible extension, **off by default**).
//! 7. **Pope, S. B. (1978)**, "An Explanation of the Turbulent Round-Jet/Plane-Jet
//!    Anomaly," *AIAA Journal*, Vol. 16, No. 3, pp. 279–281 ($C_{\varepsilon 3} = 0.79$,
//!    optional opt-in vortex-stretching round-jet correction, **off by default**).
//! 8. **Wilcox, D. C. (2006)**, *Turbulence Modeling for CFD*, 3rd ed., §4.3.2
//!    (compressible $\hat{S}_{ij} = S_{ij} - \frac{1}{2}(\nabla\cdot\mathbf{u})\delta_{ij}$
//!    form preserving exact zero invariant in 2-D compressible planar flows).

/// Which exact NASA TMR Menter SST variant is active.
///
/// The default is [`SstVariant::SstVm`], which is the exact variant used to
/// produce the published NASA TMR 2-D zero-pressure-gradient flat plate
/// (`flatplate_sst.html`) CFL3D and FUN3D reference solutions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SstVariant {
    /// **NASA TMR `SST-Vm`** (Menter 1994 + Menter 1992 vorticity production):
    ///
    /// - Inner/outer $\gamma$ derived from $\beta_i/\beta^* - \sigma_{\omega i}\kappa^2/\sqrt{\beta^*}$:
    ///   $\gamma_1 = 0.5531666666666667$, $\gamma_2 = 0.4403546666666667$.
    /// - Eddy viscosity uses vorticity magnitude $\Omega = \sqrt{2 W_{ij} W_{ij}}$:
    ///   $\mu_t = \rho a_1 k / \max(a_1 \omega, \Omega F_2)$.
    /// - Production $P = \mu_t \Omega^2$; limited in the $k$-equation to
    ///   $\tilde{P}_k = \min(P, 20 \beta^* \rho \omega k)$ (Menter 1993);
    ///   $\omega$-equation production is $(\gamma / \nu_t) P = \gamma \rho \Omega^2$.
    /// - Cross-diffusion floor $CD_{k\omega} \ge 10^{-20}$.
    /// - `m` suffix: $-\frac{2}{3}\rho k \delta_{ij}$ is omitted from momentum/energy
    ///   (unless [`CompressibleExtensions::isotropic_normal_stress`] is explicitly turned on).
    #[default]
    SstVm,

    /// **NASA TMR `SST-2003m`** (Menter, Kuntz & Langtry 2003):
    ///
    /// - $\gamma_1 = 5/9$, $\gamma_2 = 0.44$.
    /// - Eddy viscosity uses strain-rate magnitude $S = \sqrt{2 S_{ij} S_{ij}}$:
    ///   $\mu_t = \rho a_1 k / \max(a_1 \omega, S F_2)$.
    /// - Production $P = \mu_t S^2$; limited to $\tilde{P} = \min(P, 10 \beta^* \rho \omega k)$
    ///   in **both** the $k$ and $\omega$ equations (with the 2003 typo corrected per NASA TMR:
    ///   $(\gamma / \nu_t) \tilde{P}$).
    /// - Cross-diffusion floor $CD_{k\omega} \ge 10^{-10}$.
    Sst2003m,
}

/// Optional compressible turbulence extensions. **Both are off (`false`) by default**,
/// matching the baseline NASA TMR `SST-Vm` / `SST-2003m` specifications.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct CompressibleExtensions {
    /// Wilcox (1992) dilatation-dissipation correction:
    /// $\beta^* = \beta^*_0 [1 + \xi^* F(M_t)]$ with $\xi^* = 1.5$,
    /// $M_t^2 = 2 k / a^2$, $M_{t0} = 0.25$, $F(M_t) = \max(M_t^2 - M_{t0}^2, 0)$,
    /// and $\beta = \beta_0 - \beta^*_0 \xi^* F(M_t)$ (Wilcox 2006 §5.5.2).
    pub dilatation_dissipation: bool,
    /// Include $-\frac{2}{3}\rho k \delta_{ij}$ in the Reynolds stress tensor
    /// inside the momentum and total-energy equations.
    pub isotropic_normal_stress: bool,
}

/// Exact NASA TMR / Menter (1994) SST closure constants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SstConstants {
    pub sigma_k1: f64,
    pub sigma_k2: f64,
    pub sigma_w1: f64,
    pub sigma_w2: f64,
    pub beta1: f64,
    pub beta2: f64,
    pub beta_star: f64,
    pub kappa: f64,
    pub a1: f64,
    pub gamma1: f64,
    pub gamma2: f64,
    pub cd_floor: f64,
    pub prod_limiter_factor: f64,
    pub limit_omega_production: bool,
    pub use_strain_in_mut: bool,
}

impl SstConstants {
    /// Exact constants for the given [`SstVariant`].
    pub const fn for_variant(variant: SstVariant) -> Self {
        let beta1 = 0.075;
        let beta2 = 0.0828;
        let beta_star = 0.09;
        let sigma_w1 = 0.5;
        let sigma_w2 = 0.856;
        let kappa = 0.41;
        // sqrt(0.09) == 0.3 exactly in base-10; 0.3_f64 is exact to 53 bits.
        let sqrt_beta_star = 0.3;
        match variant {
            SstVariant::SstVm => Self {
                sigma_k1: 0.85,
                sigma_k2: 1.0,
                sigma_w1,
                sigma_w2,
                beta1,
                beta2,
                beta_star,
                kappa,
                a1: 0.31,
                // beta_1 / beta* - sigma_w1 * kappa^2 / sqrt(beta*) = 0.5531666666666667
                gamma1: beta1 / beta_star - sigma_w1 * kappa * kappa / sqrt_beta_star,
                // beta_2 / beta* - sigma_w2 * kappa^2 / sqrt(beta*) = 0.4403546666666667
                gamma2: beta2 / beta_star - sigma_w2 * kappa * kappa / sqrt_beta_star,
                cd_floor: 1.0e-20,
                prod_limiter_factor: 20.0,
                limit_omega_production: false,
                use_strain_in_mut: false,
            },
            SstVariant::Sst2003m => Self {
                sigma_k1: 0.85,
                sigma_k2: 1.0,
                sigma_w1,
                sigma_w2,
                beta1,
                beta2,
                beta_star,
                kappa,
                a1: 0.31,
                gamma1: 5.0 / 9.0,
                gamma2: 0.44,
                cd_floor: 1.0e-10,
                prod_limiter_factor: 10.0,
                limit_omega_production: true,
                use_strain_in_mut: true,
            },
        }
    }
}

/// Velocity-gradient invariants `(S, Omega)` from `grad_u[i][j] = d u_i / d x_j`.
///
/// - $S_{ij} = \frac{1}{2}(\partial_j u_i + \partial_i u_j)$, $S = \sqrt{2 S_{ij} S_{ij}}$.
/// - $W_{ij} = \frac{1}{2}(\partial_j u_i - \partial_i u_j)$, $\Omega = \sqrt{2 W_{ij} W_{ij}}$.
#[inline]
pub fn strain_and_vorticity(grad_u: &[[f64; 3]; 3]) -> (f64, f64) {
    let mut s_sq = 0.0;
    let mut w_sq = 0.0;
    for (i, row_i) in grad_u.iter().enumerate() {
        for (j, &g_ij) in row_i.iter().enumerate() {
            let g_ji = grad_u[j][i];
            let sij = 0.5 * (g_ij + g_ji);
            let wij = 0.5 * (g_ij - g_ji);
            s_sq += sij * sij;
            w_sq += wij * wij;
        }
    }
    ((2.0 * s_sq).sqrt(), (2.0 * w_sq).sqrt())
}

/// Pope (1978, *AIAA J.* 16(3):279–281) vortex-stretching closure constant
/// $C_{\varepsilon 3} = 0.79$ in the $\varepsilon$-equation, which transforms to
/// $\beta_{2,\text{eff}} = \beta_2 - \beta^* C_{\varepsilon 3} \chi$ in the
/// outer ($k$–$\varepsilon$) branch of Menter SST.
pub const POPE_C_EPS3: f64 = 0.79;

/// Pope (1978) dimensionless vortex-stretching invariant:
///
/// $$\chi = \frac{W_{ij} W_{jk} \hat{S}_{ki}}{(\beta^* \omega)^3}$$
///
/// where $W_{ij} = \frac{1}{2}(\partial_j u_i - \partial_i u_j)$ and
/// $\hat{S}_{ki} = S_{ki} - \frac{1}{2}(\nabla \cdot \mathbf{u})\delta_{ki}$
/// (Wilcox 2006 §4.3.2 compressible modification).
///
/// # Geometric properties
/// - **Identically zero in any 2-D planar flow** (compressible or incompressible),
///   because $W^2$ is nonzero only on the in-plane $2\times 2$ block where
///   $\hat{S}_{11} + \hat{S}_{22} = (S_{11} + S_{22}) - (S_{11} + S_{22}) = 0$.
/// - **Positive in spreading axisymmetric and 3-D round jets**, where the hoop
///   strain $S_{\theta\theta} = u_r / r > 0$ produces
///   $W_{ij} W_{jk} \hat{S}_{ki} = w_{zr}^2 (u_r / r) > 0$.
/// - **Coordinate-frame invariant** (scalar trace of $W^2 \hat{S}$).
#[inline]
pub fn pope_vortex_stretching_invariant(
    grad_u: &[[f64; 3]; 3],
    beta_star: f64,
    omega: f64,
) -> f64 {
    let mut s = [[0.0f64; 3]; 3];
    let mut w = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            s[i][j] = 0.5 * (grad_u[i][j] + grad_u[j][i]);
            w[i][j] = 0.5 * (grad_u[i][j] - grad_u[j][i]);
        }
    }
    let half_div = 0.5 * (grad_u[0][0] + grad_u[1][1] + grad_u[2][2]);
    s[0][0] -= half_div;
    s[1][1] -= half_div;
    s[2][2] -= half_div;

    let mut num = 0.0;
    for (i, w_i) in w.iter().enumerate() {
        for (j, &wij) in w_i.iter().enumerate() {
            if wij == 0.0 {
                continue;
            }
            for (k, s_k) in s.iter().enumerate() {
                num += wij * w[j][k] * s_k[i];
            }
        }
    }
    let bw = beta_star * omega;
    let denom = bw * bw * bw;
    if denom > 1e-90 {
        num / denom
    } else {
        0.0
    }
}

/// Effective outer SST $\omega$-destruction coefficient $\beta_{2,\text{eff}}$
/// under Pope's (1978) vortex-stretching round-jet correction:
///
/// $$\beta_{2,\text{eff}} = \mathrm{clamp}\!\left(\beta_2 - \beta^* C_{\varepsilon 3} \chi,\; 0.5\,\beta_2,\; 1.5\,\beta_2\right)$$
///
/// with $C_{\varepsilon 3} = 0.79$ ([`POPE_C_EPS3`]).
///
/// In the $k$–$\varepsilon \to k$–$\omega$ transformation ($\varepsilon = \beta^* \omega k$,
/// $\beta_2 = (C_{\varepsilon 2} - 1)\beta^*$), Pope's $+C_{\varepsilon 3} \chi \rho \varepsilon^2/k$
/// dissipation-production term maps identically to $-\beta^* C_{\varepsilon 3} \chi$ in $\beta_2$.
/// Using the exact signed $\chi$ preserves Pope (1978) Eq. (7) in both the inner spreading
/// shear layer ($\chi > 0 \implies \beta_{2,\text{eff}} < \beta_2$) and the outer entrainment
/// edge ($\chi < 0$), while the $[0.5\,\beta_2, 1.5\,\beta_2]$ clamp prevents non-positive
/// $\omega$-destruction during startup transients.
#[inline]
pub fn pope_beta2_effective(beta2: f64, beta_star: f64, chi: f64) -> f64 {
    (beta2 - beta_star * POPE_C_EPS3 * chi).clamp(0.5 * beta2, 1.5 * beta2)
}

/// Inputs to the point-wise SST closure evaluation.
#[derive(Clone, Copy, Debug)]
pub struct SstPointInput {
    pub rho: f64,
    pub mu: f64,
    /// Sound speed $a$ [m/s] (only used when dilatation-dissipation is enabled).
    pub sound_speed: f64,
    pub k: f64,
    pub omega: f64,
    /// Distance $d$ to the nearest solid wall (`f64::INFINITY` for wall-free shear flows).
    pub wall_dist: f64,
    /// Velocity gradient `grad_u[i][j] = d u_i / d x_j`.
    pub grad_u: [[f64; 3]; 3],
    /// $\nabla k \cdot \nabla \omega$.
    pub grad_k_dot_grad_w: f64,
}

/// Outputs of the point-wise SST closure evaluation.
#[derive(Clone, Copy, Debug)]
pub struct SstPointOutput {
    pub f1: f64,
    pub f2: f64,
    pub mu_t: f64,
    pub sigma_k: f64,
    pub sigma_w: f64,
    pub beta: f64,
    pub beta_star: f64,
    pub gamma: f64,
    /// Limited production in the $k$-equation, $\tilde{P}_k$.
    pub p_k: f64,
    /// Production term in the $\omega$-equation, $(\gamma / \nu_t) P_\omega$.
    pub p_w: f64,
    /// Raw cross-diffusion term $2 (1 - F_1) \rho \sigma_{\omega 2} (\nabla k \cdot \nabla \omega) / \omega$.
    pub cd_term: f64,
    /// Total net source for $\rho k$: $\tilde{P}_k - \beta^* \rho \omega k$.
    pub source_k: f64,
    /// Total net source for $\rho \omega$: $P_\omega - \beta \rho \omega^2 + CD$.
    pub source_w: f64,
    /// Non-negative explicit part of $k$ source ($\tilde{P}_k \ge 0$).
    pub s_k_pos: f64,
    /// Non-negative explicit part of $\omega$ source ($P_\omega + \max(CD, 0) \ge 0$).
    pub s_w_pos: f64,
    /// Non-negative point-implicit destruction rate for $\rho k$: $d_k = \beta^* \omega$.
    pub d_rate_k: f64,
    /// Non-negative point-implicit destruction rate for $\rho \omega$:
    /// $d_\omega = \beta \omega + \max(-CD, 0) / (\rho \omega)$.
    pub d_rate_w: f64,
}

/// Evaluate the Menter $k$–$\omega$ SST blending functions, eddy viscosity, and
/// source terms at a single point (with the Pope round-jet correction disabled).
///
/// When `wall_dist` is infinite or non-positive/NaN-free free-shear (`wall_dist.is_infinite()`),
/// $F_1 = 0$ and $F_2 = 0$ identically (outer $k$–$\varepsilon$ mode).
pub fn evaluate_sst_point(
    inp: &SstPointInput,
    c: &SstConstants,
    comp: &CompressibleExtensions,
) -> SstPointOutput {
    evaluate_sst_point_with_pope(inp, c, comp, false)
}

/// Evaluate the Menter $k$–$\omega$ SST blending functions, eddy viscosity, and
/// source terms at a single point, with optional Pope (1978) / Wilcox (2006)
/// vortex-stretching round-jet correction on the outer $\beta_2$ coefficient.
///
/// When `pope_round_jet == false` (the default), no vortex-stretching algebra is
/// executed and the result is bitwise identical to baseline NASA TMR SST.
pub fn evaluate_sst_point_with_pope(
    inp: &SstPointInput,
    c: &SstConstants,
    comp: &CompressibleExtensions,
    pope_round_jet: bool,
) -> SstPointOutput {
    let rho = inp.rho.max(1e-30);
    let nu = (inp.mu / rho).max(1e-30);
    let k = inp.k.max(1e-30);
    let omega = inp.omega.max(1e-30);

    let (s_mag, omega_mag) = strain_and_vorticity(&inp.grad_u);

    // Blending functions F1 and F2 (Menter 1994 Eqs. 6-7, A5-A8; NASA TMR sst.html).
    let (f1, f2) = if inp.wall_dist.is_finite() && inp.wall_dist > 0.0 {
        let d = inp.wall_dist;
        let d2 = d * d;
        let sqrt_k = k.sqrt();

        let cd_kw = (2.0 * rho * c.sigma_w2 * inp.grad_k_dot_grad_w / omega).max(c.cd_floor);
        let t1 = sqrt_k / (c.beta_star * omega * d);
        let t2 = 500.0 * nu / (d2 * omega);
        let t3 = 4.0 * rho * c.sigma_w2 * k / (cd_kw * d2);
        let arg1 = t1.max(t2).min(t3).min(10.0); // tanh(10^4) == 1.0 in f64
        let f1 = (arg1 * arg1 * arg1 * arg1).tanh();

        let arg2 = (2.0 * t1).max(t2).min(100.0); // tanh(100^2) == 1.0 in f64
        let f2 = (arg2 * arg2).tanh();
        (f1, f2)
    } else {
        (0.0, 0.0)
    };

    // Blended constants: phi = F1 * phi1 + (1 - F1) * phi2.
    let one_m_f1 = 1.0 - f1;
    let sigma_k = f1 * c.sigma_k1 + one_m_f1 * c.sigma_k2;
    let sigma_w = f1 * c.sigma_w1 + one_m_f1 * c.sigma_w2;
    let beta2_eff = if pope_round_jet {
        let chi = pope_vortex_stretching_invariant(&inp.grad_u, c.beta_star, omega);
        pope_beta2_effective(c.beta2, c.beta_star, chi)
    } else {
        c.beta2
    };
    let beta_0 = f1 * c.beta1 + one_m_f1 * beta2_eff;
    let gamma = f1 * c.gamma1 + one_m_f1 * c.gamma2;

    // Optional Wilcox (1992) dilatation-dissipation compressible extension (off by default).
    let (beta_star, beta) = if comp.dilatation_dissipation && inp.sound_speed > 0.0 {
        let mt2 = 2.0 * k / (inp.sound_speed * inp.sound_speed);
        let f_mt = (mt2 - 0.25 * 0.25).max(0.0);
        let xi_star = 1.5;
        let bs = c.beta_star * (1.0 + xi_star * f_mt);
        let b = (beta_0 - c.beta_star * xi_star * f_mt).max(0.0);
        (bs, b)
    } else {
        (c.beta_star, beta_0)
    };

    // Eddy viscosity: mu_t = rho * a1 * k / max(a1 * omega, invariant * F2).
    let inv_mut = if c.use_strain_in_mut { s_mag } else { omega_mag };
    let denom = (c.a1 * omega).max(inv_mut * f2);
    let mu_t = if denom > 0.0 { (rho * c.a1 * k / denom).max(0.0) } else { 0.0 };

    // Production terms.
    let inv_sq = inv_mut * inv_mut;
    let p_raw = mu_t * inv_sq;
    let p_cap = c.prod_limiter_factor * beta_star * rho * omega * k;
    let p_k = p_raw.min(p_cap).max(0.0);

    let p_w = if c.limit_omega_production {
        // SST-2003m: (gamma / nu_t) * min(P, 10 * beta* * rho * omega * k).
        // Avoid 0/0 when mu_t -> 0 by observing p_raw / nu_t = rho * inv_sq.
        if p_raw <= p_cap {
            gamma * rho * inv_sq
        } else if mu_t > 1e-30 {
            (gamma * rho / mu_t) * p_cap
        } else {
            0.0
        }
    } else {
        // SST-Vm (NASA TMR): (gamma / nu_t) * (mu_t * Omega^2) = gamma * rho * Omega^2.
        gamma * rho * inv_sq
    };

    // Cross-diffusion term in omega equation.
    let cd_term = 2.0 * one_m_f1 * rho * c.sigma_w2 * inp.grad_k_dot_grad_w / omega;

    // Destruction terms and positive/point-implicit split.
    let dest_k = beta_star * rho * omega * k;
    let dest_w = beta * rho * omega * omega;

    let source_k = p_k - dest_k;
    let source_w = p_w - dest_w + cd_term;

    let s_k_pos = p_k;
    let d_rate_k = beta_star * omega;

    let (cd_pos, cd_neg_mag) = if cd_term >= 0.0 { (cd_term, 0.0) } else { (0.0, -cd_term) };
    let s_w_pos = p_w + cd_pos;
    let d_rate_w = beta * omega + cd_neg_mag / (rho * omega);

    SstPointOutput {
        f1,
        f2,
        mu_t,
        sigma_k,
        sigma_w,
        beta,
        beta_star,
        gamma,
        p_k,
        p_w,
        cd_term,
        source_k,
        source_w,
        s_k_pos,
        s_w_pos,
        d_rate_k,
        d_rate_w,
    }
}
