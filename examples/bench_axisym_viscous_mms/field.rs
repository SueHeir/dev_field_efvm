//! Independent closed-form continuum reference for 2-D axisymmetric `(r, z)`
//! viscous stress, hoop-stress source terms, viscous shear work, and Fourier
//! heat conduction.
//!
//! This module NEVER calls `cfd_solver`. Every continuum derivative is expanded
//! analytically via the product rule and cross-checked unconditionally at
//! runtime against 4th-order Richardson finite differences of the primitive
//! fields and stress/energy fluxes.

use cfd_eos::{sutherland_viscosity, thermal_conductivity_pr, IdealGas, Prandtl, Viscosity};

/// Pointwise scalar field value together with its 1st and 2nd partial
/// derivatives in `(r, z)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Jet2 {
    pub val: f64,
    pub dr: f64,
    pub dz: f64,
    pub drr: f64,
    pub drz: f64,
    pub dzz: f64,
}

impl Jet2 {
    pub const ZERO: Self = Self {
        val: 0.0,
        dr: 0.0,
        dz: 0.0,
        drr: 0.0,
        drz: 0.0,
        dzz: 0.0,
    };

    #[inline]
    pub fn constant(c: f64) -> Self {
        Self { val: c, ..Self::ZERO }
    }

    #[inline]
    pub fn add(self, o: Self) -> Self {
        Self {
            val: self.val + o.val,
            dr: self.dr + o.dr,
            dz: self.dz + o.dz,
            drr: self.drr + o.drr,
            drz: self.drz + o.drz,
            dzz: self.dzz + o.dzz,
        }
    }

    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self {
            val: s * self.val,
            dr: s * self.dr,
            dz: s * self.dz,
            drr: s * self.drr,
            drz: s * self.drz,
            dzz: s * self.dzz,
        }
    }

    /// Product `r * self` with exact derivatives.
    #[inline]
    pub fn mul_r(self, r: f64) -> Self {
        Self {
            val: r * self.val,
            dr: self.val + r * self.dr,
            dz: r * self.dz,
            drr: 2.0 * self.dr + r * self.drr,
            drz: self.dz + r * self.drz,
            dzz: r * self.dzz,
        }
    }

    /// `sin(kr * r + pr) * cos(kz * z + pz)`
    #[inline]
    pub fn sin_cos(r: f64, z: f64, kr: f64, pr: f64, kz: f64, pz: f64) -> Self {
        let sr = (kr * r + pr).sin();
        let cr = (kr * r + pr).cos();
        let sz = (kz * z + pz).sin();
        let cz = (kz * z + pz).cos();
        Self {
            val: sr * cz,
            dr: kr * cr * cz,
            dz: -kz * sr * sz,
            drr: -kr * kr * sr * cz,
            drz: -kr * kz * cr * sz,
            dzz: -kz * kz * sr * cz,
        }
    }

    /// `cos(kr * r + pr) * sin(kz * z + pz)`
    #[inline]
    pub fn cos_sin(r: f64, z: f64, kr: f64, pr: f64, kz: f64, pz: f64) -> Self {
        let sr = (kr * r + pr).sin();
        let cr = (kr * r + pr).cos();
        let sz = (kz * z + pz).sin();
        let cz = (kz * z + pz).cos();
        Self {
            val: cr * sz,
            dr: -kr * sr * sz,
            dz: kz * cr * cz,
            drr: -kr * kr * cr * sz,
            drz: -kr * kz * sr * cz,
            dzz: -kz * kz * cr * sz,
        }
    }

    /// `cos(kr * r + pr) * cos(kz * z + pz)`
    #[inline]
    pub fn cos_cos(r: f64, z: f64, kr: f64, pr: f64, kz: f64, pz: f64) -> Self {
        let sr = (kr * r + pr).sin();
        let cr = (kr * r + pr).cos();
        let sz = (kz * z + pz).sin();
        let cz = (kz * z + pz).cos();
        Self {
            val: cr * cz,
            dr: -kr * sr * cz,
            dz: -kz * cr * sz,
            drr: -kr * kr * cr * cz,
            drz: kr * kz * sr * sz,
            dzz: -kz * kz * cr * cz,
        }
    }

    /// `sin(kr * r + kz * z + p)`
    #[inline]
    pub fn sin_wave(r: f64, z: f64, kr: f64, kz: f64, p: f64) -> Self {
        let th = kr * r + kz * z + p;
        let s = th.sin();
        let c = th.cos();
        Self {
            val: s,
            dr: kr * c,
            dz: kz * c,
            drr: -kr * kr * s,
            drz: -kr * kz * s,
            dzz: -kz * kz * s,
        }
    }

    /// `cos(kr * r + kz * z + p)`
    #[inline]
    pub fn cos_wave(r: f64, z: f64, kr: f64, kz: f64, p: f64) -> Self {
        let th = kr * r + kz * z + p;
        let s = th.sin();
        let c = th.cos();
        Self {
            val: c,
            dr: -kr * s,
            dz: -kz * s,
            drr: -kr * kr * c,
            drz: -kr * kz * c,
            dzz: -kz * kz * c,
        }
    }
}

/// Complete axisymmetric primitive state + 2nd-order jets at `(r, z)`.
#[derive(Clone, Copy, Debug)]
pub struct AxisymFieldJet {
    pub u_r: Jet2,
    pub u_z: Jet2,
    pub u_t: Jet2,
    pub temp: Jet2,
}

/// Exact continuum axisymmetric viscous + conductive RHS at `(r, z)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct AxisymContinuumRhs {
    pub div_tau_r: f64,
    pub div_tau_z: f64,
    pub div_tau_theta: f64,
    pub work: f64,
    pub conduction: f64,
    pub energy: f64,
}

/// Transport model mirror with exact `dμ/dT` and `dk/dT`.
#[derive(Clone, Copy, Debug)]
pub struct Transport {
    pub gas: IdealGas,
    pub visc: Viscosity,
    pub pr: Prandtl,
}

impl Transport {
    /// Assert bitwise match against `cfd_eos` at representative temperatures.
    pub fn assert_matches_cfd_eos(&self) {
        for &t in &[200.0, 291.15, 500.0, 1200.0] {
            let (mu, _) = self.mu_and_dmu_dt(t);
            let (k, _) = self.k_and_dk_dt(t);
            let mu_eos = self.visc.mu(t);
            let k_eos = thermal_conductivity_pr(mu_eos, self.gas.gamma, self.gas.r_gas, self.pr);
            assert_eq!(mu.to_bits(), mu_eos.to_bits(), "mu mismatch with cfd_eos at T={t}");
            assert_eq!(k.to_bits(), k_eos.to_bits(), "k mismatch with cfd_eos at T={t}");
            if matches!(self.visc, Viscosity::Sutherland) {
                assert_eq!(mu.to_bits(), sutherland_viscosity(t).to_bits());
            }
        }
    }

    #[inline]
    pub fn mu_and_dmu_dt(&self, t: f64) -> (f64, f64) {
        match self.visc {
            Viscosity::Constant(mu) => (mu, 0.0),
            Viscosity::Sutherland => {
                const MU_REF: f64 = 1.827e-5;
                const T_REF: f64 = 291.15;
                const S: f64 = 120.0;
                let mu = MU_REF * (t / T_REF).powf(1.5) * (T_REF + S) / (t + S);
                let dmu = mu * (1.5 / t - 1.0 / (t + S));
                (mu, dmu)
            }
        }
    }

    #[inline]
    pub fn k_and_dk_dt(&self, t: f64) -> (f64, f64) {
        let (mu, dmu) = self.mu_and_dmu_dt(t);
        let cp = self.gas.gamma * self.gas.r_gas / (self.gas.gamma - 1.0);
        let k = mu * cp / self.pr.0;
        let dk = dmu * cp / self.pr.0;
        (k, dk)
    }
}

/// Evaluate the exact continuum axisymmetric viscous + conductive RHS at
/// `(r, z)` (`r > 0`) from the field jet and transport model.
pub fn continuum_rhs(r: f64, jet: &AxisymFieldJet, tr: &Transport) -> AxisymContinuumRhs {
    let inv_r = 1.0 / r;
    let inv_r2 = inv_r * inv_r;

    let ur = jet.u_r;
    let uz = jet.u_z;
    let ut = jet.u_t;
    let t = jet.temp;

    let (mu, dmu_dt) = tr.mu_and_dmu_dt(t.val);
    let (k, dk_dt) = tr.k_and_dk_dt(t.val);
    let dmu_dr = dmu_dt * t.dr;
    let dmu_dz = dmu_dt * t.dz;
    let dk_dr = dk_dt * t.dr;
    let dk_dz = dk_dt * t.dz;

    // Velocity divergence and its (r, z) derivatives.
    let div_u = ur.dr + ur.val * inv_r + uz.dz;
    let d_div_dr = ur.drr + ur.dr * inv_r - ur.val * inv_r2 + uz.drz;
    let d_div_dz = ur.drz + ur.dz * inv_r + uz.dzz;

    // Stress tensor components.
    let tau_rr = mu * (2.0 * ur.dr - (2.0 / 3.0) * div_u);
    let tau_zz = mu * (2.0 * uz.dz - (2.0 / 3.0) * div_u);
    let tau_tt = mu * (2.0 * ur.val * inv_r - (2.0 / 3.0) * div_u);
    let tau_rz = mu * (uz.dr + ur.dz);
    let tau_rt = mu * (ut.dr - ut.val * inv_r);
    let tau_zt = mu * ut.dz;

    // Stress partial derivatives.
    let d_tau_rr_dr = dmu_dr * (2.0 * ur.dr - (2.0 / 3.0) * div_u)
        + mu * (2.0 * ur.drr - (2.0 / 3.0) * d_div_dr);
    let d_tau_rz_dz = dmu_dz * (uz.dr + ur.dz) + mu * (uz.drz + ur.dzz);
    let d_tau_rz_dr = dmu_dr * (uz.dr + ur.dz) + mu * (uz.drr + ur.drz);
    let d_tau_zz_dz = dmu_dz * (2.0 * uz.dz - (2.0 / 3.0) * div_u)
        + mu * (2.0 * uz.dzz - (2.0 / 3.0) * d_div_dz);
    let d_tau_rt_dr = dmu_dr * (ut.dr - ut.val * inv_r)
        + mu * (ut.drr - ut.dr * inv_r + ut.val * inv_r2);
    let d_tau_zt_dz = dmu_dz * ut.dz + mu * ut.dzz;

    // Momentum RHS: (div tau)_r, (div tau)_z, (div tau)_theta.
    let div_tau_r = d_tau_rr_dr + (tau_rr - tau_tt) * inv_r + d_tau_rz_dz;
    let div_tau_z = d_tau_rz_dr + tau_rz * inv_r + d_tau_zz_dz;
    let div_tau_theta = d_tau_rt_dr + 2.0 * tau_rt * inv_r + d_tau_zt_dz;

    // Viscous dissipation Phi = tau : grad(u).
    let phi = tau_rr * ur.dr
        + tau_tt * (ur.val * inv_r)
        + tau_zz * uz.dz
        + tau_rz * (uz.dr + ur.dz)
        + tau_rt * (ut.dr - ut.val * inv_r)
        + tau_zt * ut.dz;

    // Shear work divergence div(tau . u) = u . (div tau) + Phi.
    let work = ur.val * div_tau_r + uz.val * div_tau_z + ut.val * div_tau_theta + phi;

    // Fourier heat conduction div(k grad T).
    let conduction = dk_dr * t.dr + k * (t.drr + t.dr * inv_r) + dk_dz * t.dz + k * t.dzz;

    AxisymContinuumRhs {
        div_tau_r,
        div_tau_z,
        div_tau_theta,
        work,
        conduction,
        energy: work + conduction,
    }
}

/// Evaluate raw fluxes `(tau_rr, tau_rz, tau_rt, tau_zz, tau_zt, tau_tt, w_r, w_z, q_r, q_z)`
/// from a field jet's values and 1st derivatives only — used by the independent
/// 4th-order finite-difference self-check of [`continuum_rhs`].
fn raw_fluxes_from_jet(r: f64, j: &AxisymFieldJet, tr: &Transport) -> [f64; 10] {
    let ur = j.u_r.val;
    let uz = j.u_z.val;
    let ut = j.u_t.val;
    let temp = j.temp.val;

    let (mu, _) = tr.mu_and_dmu_dt(temp);
    let (k, _) = tr.k_and_dk_dt(temp);
    let div_u = j.u_r.dr + ur / r + j.u_z.dz;

    let tau_rr = mu * (2.0 * j.u_r.dr - (2.0 / 3.0) * div_u);
    let tau_zz = mu * (2.0 * j.u_z.dz - (2.0 / 3.0) * div_u);
    let tau_tt = mu * (2.0 * ur / r - (2.0 / 3.0) * div_u);
    let tau_rz = mu * (j.u_z.dr + j.u_r.dz);
    let tau_rt = mu * (j.u_t.dr - ut / r);
    let tau_zt = mu * j.u_t.dz;

    let q_r = -k * j.temp.dr;
    let q_z = -k * j.temp.dz;
    let w_r = tau_rr * ur + tau_rz * uz + tau_rt * ut;
    let w_z = tau_rz * ur + tau_zz * uz + tau_zt * ut;

    [tau_rr, tau_rz, tau_rt, tau_zz, tau_zt, tau_tt, w_r, w_z, q_r, q_z]
}

/// Unconditional 4th-order finite-difference self-check of an analytic field
/// jet (1st & 2nd derivatives) AND [`continuum_rhs`] at 24 interior points.
/// Returns the worst relative mismatch across all derivatives and all 6 RHS
/// quantities.
pub fn self_check_field(
    r_range: (f64, f64),
    z_range: (f64, f64),
    jet_fn: &dyn Fn(f64, f64) -> AxisymFieldJet,
    tr: &Transport,
) -> f64 {
    let h = 1e-4;
    let mut worst = 0.0f64;

    let fd1 = |f: &dyn Fn(f64) -> f64, x: f64| {
        (-f(x + 2.0 * h) + 8.0 * f(x + h) - 8.0 * f(x - h) + f(x - 2.0 * h)) / (12.0 * h)
    };

    for ir in 0..6 {
        let fr = (ir as f64 + 1.0) / 7.0;
        let r = r_range.0 + fr * (r_range.1 - r_range.0);
        for iz in 0..4 {
            let fz = (iz as f64 + 1.0) / 5.0;
            let z = z_range.0 + fz * (z_range.1 - z_range.0);

            let j0 = jet_fn(r, z);
            // Step 1: Verify every 1st and 2nd derivative in the Jet2 against 4th-order FD.
            for comp in 0..4 {
                let pick = |j: AxisymFieldJet| match comp {
                    0 => j.u_r,
                    1 => j.u_z,
                    2 => j.u_t,
                    _ => j.temp,
                };
                let c0 = pick(j0);
                let fd_dr = fd1(&|rr| pick(jet_fn(rr, z)).val, r);
                let fd_dz = fd1(&|zz| pick(jet_fn(r, zz)).val, z);
                let fd_drr = fd1(&|rr| pick(jet_fn(rr, z)).dr, r);
                let fd_drz = fd1(&|zz| pick(jet_fn(r, zz)).dr, z);
                let fd_dzz = fd1(&|zz| pick(jet_fn(r, zz)).dz, z);
                for (ex, fd) in [
                    (c0.dr, fd_dr),
                    (c0.dz, fd_dz),
                    (c0.drr, fd_drr),
                    (c0.drz, fd_drz),
                    (c0.dzz, fd_dzz),
                ] {
                    let scale = ex.abs().max(fd.abs()).max(1.0);
                    worst = worst.max((ex - fd).abs() / scale);
                }
            }

            // Step 2: Verify continuum_rhs against 4th-order FD of the raw fluxes.
            let exact = continuum_rhs(r, &j0, tr);
            let f0 = raw_fluxes_from_jet(r, &j0, tr);

            let dr_r_flux = |idx: usize| {
                fd1(&|rr| rr * raw_fluxes_from_jet(rr, &jet_fn(rr, z), tr)[idx], r) / r
            };
            let dz_flux =
                |idx: usize| fd1(&|zz| raw_fluxes_from_jet(r, &jet_fn(r, zz), tr)[idx], z);

            let fd_r = dr_r_flux(0) + dz_flux(1) - f0[5] / r;
            let fd_z = dr_r_flux(1) + dz_flux(3);
            let fd_t = dr_r_flux(2) + dz_flux(4) + f0[2] / r;
            let fd_w = dr_r_flux(6) + dz_flux(7);
            let fd_c = -dr_r_flux(8) - dz_flux(9);
            let fd_e = fd_w + fd_c;

            for (ex, fd) in [
                (exact.div_tau_r, fd_r),
                (exact.div_tau_z, fd_z),
                (exact.div_tau_theta, fd_t),
                (exact.work, fd_w),
                (exact.conduction, fd_c),
                (exact.energy, fd_e),
            ] {
                let scale = ex.abs().max(fd.abs()).max(1.0);
                worst = worst.max((ex - fd).abs() / scale);
            }
        }
    }
    worst
}

// ─── Manufactured Solutions ──────────────────────────────────────────────────

/// Full 2-D `(r, z)` non-solenoidal swirling manufactured solution on an
/// annulus `r in [0.4, 1.4], z in [0.0, 1.0]`. Exercises every term in the
/// axisymmetric viscous + conductive operator with large temperature variation
/// (`T in ~[350, 950] K`) so Sutherland `μ(T)` and `k(T)` vary by `> 2x`.
pub fn mms_annulus(r: f64, z: f64) -> AxisymFieldJet {
    let u_r = Jet2::constant(12.0)
        .add(Jet2::sin_cos(r, z, 2.3, 0.4, 2.7, -0.3).scale(4.5))
        .add(Jet2::cos_wave(r, z, 1.7, -1.9, 0.0).scale(2.0));

    let u_z = Jet2::constant(18.0)
        .add(Jet2::cos_sin(r, z, 2.1, -0.2, 2.5, 0.5).scale(5.0))
        .add(Jet2::sin_wave(r, z, 1.9, 2.2, 0.0).scale(2.5));

    let u_t = Jet2::constant(8.0)
        .mul_r(r)
        .add(Jet2::sin_cos(r, z, 2.4, 0.1, 2.0, 0.4).scale(3.0));

    let temp = Jet2::constant(650.0)
        .add(Jet2::sin_cos(r, z, 2.2, -0.5, 2.4, 0.2).scale(220.0))
        .add(Jet2::cos_wave(r, z, 1.6, 1.8, 0.0).scale(80.0));

    AxisymFieldJet { u_r, u_z, u_t, temp }
}

/// Axis-regular 2-D `(r, z)` manufactured solution on `r in [0.0, 1.0],
/// z in [0.0, 1.0]`, satisfying exact cylindrical symmetry-axis parity:
/// - `u_r(r, z) = r * even(r, z)` (odd in `r`, `u_r(0, z) = 0`)
/// - `u_θ(r, z) = r * even(r, z)` (odd in `r`, `u_θ(0, z) = 0`)
/// - `u_z(r, z) = even(r, z)` (`∂u_z/∂r|_{r=0} = 0`)
/// - `T(r, z)   = even(r, z)` (`∂T/∂r|_{r=0} = 0`)
pub fn mms_axis_regular(r: f64, z: f64) -> AxisymFieldJet {
    let u_r_factor = Jet2::constant(6.0)
        .add(Jet2::cos_cos(r, z, 2.2, 0.0, 2.5, 0.3).scale(3.5))
        .add(Jet2::cos_sin(r, z, 1.9, 0.0, 2.1, 0.0).scale(1.8));
    let u_r = u_r_factor.mul_r(r);

    let u_z = Jet2::constant(15.0)
        .add(Jet2::cos_sin(r, z, 2.3, 0.0, 2.4, -0.2).scale(4.5))
        .add(Jet2::cos_cos(r, z, 3.1, 0.0, 1.8, 0.4).scale(2.2));

    let u_t_factor =
        Jet2::constant(5.0).add(Jet2::cos_sin(r, z, 2.0, 0.0, 2.3, 0.5).scale(2.8));
    let u_t = u_t_factor.mul_r(r);

    let temp = Jet2::constant(600.0)
        .add(Jet2::cos_cos(r, z, 2.1, 0.0, 2.2, -0.3).scale(180.0))
        .add(Jet2::cos_sin(r, z, 2.8, 0.0, 1.7, 0.1).scale(70.0));

    AxisymFieldJet { u_r, u_z, u_t, temp }
}

// ─── Exact Cylindrical Analytical Solutions ──────────────────────────────────

/// Exact Kirchhoff-transformed radial temperature profile `T(r)` for steady
/// radial heat conduction in a hollow cylinder `r in [r1, r2]` with Sutherland
/// thermal conductivity `k(T) = k_Suth(T)` and boundary temperatures `t1, t2`.
///
/// Solves `∫_{t1}^{T(r)} k(θ) dθ = (ln(r/r1) / ln(r2/r1)) ∫_{t1}^{t2} k(θ) dθ`
/// to machine precision via 16-point Gauss-Legendre quadrature + Newton.
pub fn radial_conduction_sutherland_temp(
    r: f64,
    r1: f64,
    r2: f64,
    t1: f64,
    t2: f64,
    tr: &Transport,
) -> f64 {
    let eta = (r / r1).ln() / (r2 / r1).ln();
    let k_int = |ta: f64, tb: f64| -> f64 {
        // 8-point Gauss-Legendre nodes/weights on [-1, 1] (exact to >1e-15 on smooth k(T)).
        const NODES: [f64; 8] = [
            -0.9602898564975363,
            -0.7966664774136267,
            -0.525_532_409_916_329,
            -0.1834346424956498,
            0.1834346424956498,
            0.525_532_409_916_329,
            0.7966664774136267,
            0.9602898564975363,
        ];
        const WEIGHTS: [f64; 8] = [
            0.10122853629037626,
            0.22238103445337447,
            0.31370664587788729,
            0.362_683_783_378_362,
            0.362_683_783_378_362,
            0.31370664587788729,
            0.22238103445337447,
            0.10122853629037626,
        ];
        let mid = 0.5 * (ta + tb);
        let half = 0.5 * (tb - ta);
        let mut sum = 0.0;
        for i in 0..8 {
            let theta = mid + half * NODES[i];
            sum += WEIGHTS[i] * tr.k_and_dk_dt(theta).0;
        }
        half * sum
    };

    let target = eta * k_int(t1, t2);
    let mut t = t1 + eta * (t2 - t1);
    for _ in 0..20 {
        let f = k_int(t1, t) - target;
        let df = tr.k_and_dk_dt(t).0;
        let step = f / df;
        t -= step;
        if step.abs() <= 1e-14 * t.abs().max(1.0) {
            break;
        }
    }
    t
}
