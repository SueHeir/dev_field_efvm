//! Multi-species two-temperature conserved and primitive state types for
//! 2-D axisymmetric compressible thermochemical nonequilibrium flows.
//!
//! Conserved vector (9 variables per cell, zero swirl `u_theta = 0`):
//! `U = [rho_N2, rho_O2, rho_NO, rho_N, rho_O, rho*u_z, rho*u_r, rho*E, rho*e_v]`
//!
//! Existing single-species `field_efvm_state::ConsVar` and `field_efvm_eos` types are
//! completely untouched.

use crate::thermo::{
    elemental_densities, invert_t, invert_tv, mixture_density, mixture_pressure,
    mixture_rho_cv_tr, mixture_rho_e_total, mixture_rho_ev, MOLAR_MASS, NUM_SPECIES, R_UNIVERSAL,
    SPECIES_R,
};

/// Number of conserved scalar entries in [`NoneqConsVar`].
pub const NUM_CONS_VARS: usize = NUM_SPECIES + 4; // 5 species + 2 momenta + rho_E + rho_ev = 9

/// 2-D axisymmetric 5-species 2-temperature conserved state.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct NoneqConsVar {
    /// Species partial densities `[N2, O2, NO, N, O]` [kg/m³].
    pub rho_s: [f64; NUM_SPECIES],
    /// Axial momentum density `rho * u_z` [kg/(m²·s)].
    pub rho_u: f64,
    /// Radial momentum density `rho * u_r` [kg/(m²·s)].
    pub rho_v: f64,
    /// Total energy density `rho * E = rho*e_tr(T) + rho*e_v(T_v) + 0.5*rho*(u_z^2 + u_r^2)` [J/m³].
    pub rho_e_tot: f64,
    /// Vibrational energy density `rho * e_v(T_v)` [J/m³].
    pub rho_ev: f64,
}

impl NoneqConsVar {
    pub const ZERO: Self = Self {
        rho_s: [0.0; NUM_SPECIES],
        rho_u: 0.0,
        rho_v: 0.0,
        rho_e_tot: 0.0,
        rho_ev: 0.0,
    };

    /// Total mixture density `rho = sum_s rho_s` [kg/m³].
    #[inline]
    pub fn rho(&self) -> f64 {
        mixture_density(&self.rho_s)
    }

    /// Velocity components `(u_z, u_r)` [m/s].
    #[inline]
    pub fn velocity(&self) -> (f64, f64) {
        let inv_rho = 1.0 / self.rho();
        (self.rho_u * inv_rho, self.rho_v * inv_rho)
    }

    /// Kinetic energy density `0.5 * rho * (u_z^2 + u_r^2)` [J/m³].
    #[inline]
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * (self.rho_u * self.rho_u + self.rho_v * self.rho_v) / self.rho()
    }

    /// Total internal energy density `rho * e = rho * E - KE` [J/m³].
    #[inline]
    pub fn rho_e_internal(&self) -> f64 {
        self.rho_e_tot - self.kinetic_energy()
    }

    /// Elemental nitrogen and oxygen mass densities `(rho_N_elem, rho_O_elem)` [kg/m³].
    #[inline]
    pub fn elemental_densities(&self) -> (f64, f64) {
        elemental_densities(&self.rho_s)
    }

    /// Construct from primitive quantities `(rho_s, u_z, u_r, T, T_v)`.
    pub fn from_prim(rho_s: [f64; NUM_SPECIES], u: f64, v: f64, t: f64, tv: f64) -> Self {
        let rho = mixture_density(&rho_s);
        let rho_ev = mixture_rho_ev(&rho_s, tv);
        let rho_e_int = mixture_rho_e_total(&rho_s, t, tv);
        let ke = 0.5 * rho * (u * u + v * v);
        Self {
            rho_s,
            rho_u: rho * u,
            rho_v: rho * v,
            rho_e_tot: rho_e_int + ke,
            rho_ev,
        }
    }

    /// Construct a uniform dry-air freestream from total density `rho_inf` [kg/m³],
    /// axial velocity `u_inf` [m/s], static temperature `t_inf` [K], and mole fractions `x_s`.
    pub fn from_rho_u_t_mole_fractions(
        rho_inf: f64,
        u_inf: f64,
        t_inf: f64,
        x_s: [f64; NUM_SPECIES],
    ) -> Self {
        let mut m_mix = 0.0;
        let sum_x: f64 = x_s.iter().sum();
        let inv_sum = 1.0 / sum_x.max(1e-30);
        for s in 0..NUM_SPECIES {
            m_mix += (x_s[s] * inv_sum) * MOLAR_MASS[s];
        }
        let mut rho_s = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            let y_s = (x_s[s] * inv_sum) * MOLAR_MASS[s] / m_mix;
            rho_s[s] = rho_inf * y_s;
        }
        Self::from_prim(rho_s, u_inf, 0.0, t_inf, t_inf)
    }

    /// Construct from static pressure `p_inf` [Pa], axial velocity `u_inf` [m/s],
    /// static temperature `t_inf` [K], and mole fractions `x_s`.
    pub fn from_p_u_t_mole_fractions(
        p_inf: f64,
        u_inf: f64,
        t_inf: f64,
        x_s: [f64; NUM_SPECIES],
    ) -> Self {
        let sum_x: f64 = x_s.iter().sum();
        let inv_sum = 1.0 / sum_x.max(1e-30);
        let c_tot = p_inf / (R_UNIVERSAL * t_inf);
        let mut rho_s = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            rho_s[s] = (x_s[s] * inv_sum) * c_tot * MOLAR_MASS[s];
        }
        Self::from_prim(rho_s, u_inf, 0.0, t_inf, t_inf)
    }

    /// Decode primitive variables using initial temperature guesses `(t_guess, tv_guess)`.
    #[inline]
    pub fn decode(&self, t_guess: f64, tv_guess: f64) -> NoneqPrimVar {
        let rho = self.rho().max(1e-30);
        let inv_rho = 1.0 / rho;
        let u = self.rho_u * inv_rho;
        let v = self.rho_v * inv_rho;
        let ke = 0.5 * rho * (u * u + v * v);
        let rho_e_int = self.rho_e_tot - ke;
        let tv = invert_tv(&self.rho_s, self.rho_ev.max(0.0), tv_guess);
        let t = invert_t(&self.rho_s, rho_e_int - self.rho_ev.max(0.0), t_guess);
        let p = mixture_pressure(&self.rho_s, t);
        let mut y_s = [0.0; NUM_SPECIES];
        let mut rho_r = 0.0;
        for s in 0..NUM_SPECIES {
            y_s[s] = self.rho_s[s] * inv_rho;
            rho_r += self.rho_s[s] * SPECIES_R[s];
        }
        let rho_cv_tr = mixture_rho_cv_tr(&self.rho_s, t).max(1e-30);
        let gamma_f = 1.0 + rho_r / rho_cv_tr;
        let a_f = (gamma_f * p * inv_rho).max(1.0).sqrt();
        NoneqPrimVar {
            rho_s: self.rho_s,
            y_s,
            rho,
            u,
            v,
            p,
            t,
            tv,
            e_tot: self.rho_e_tot * inv_rho,
            h_tot: (self.rho_e_tot + p) * inv_rho,
            e_v: self.rho_ev * inv_rho,
            gamma_f,
            a_f,
        }
    }

    /// Pack into a flat `[f64; 9]` slice for MPI communication.
    #[inline]
    pub fn to_array(&self) -> [f64; NUM_CONS_VARS] {
        [
            self.rho_s[0],
            self.rho_s[1],
            self.rho_s[2],
            self.rho_s[3],
            self.rho_s[4],
            self.rho_u,
            self.rho_v,
            self.rho_e_tot,
            self.rho_ev,
        ]
    }

    /// Unpack from a flat `&[f64]` slice of length >= 9.
    #[inline]
    pub fn from_slice(a: &[f64]) -> Self {
        Self {
            rho_s: [a[0], a[1], a[2], a[3], a[4]],
            rho_u: a[5],
            rho_v: a[6],
            rho_e_tot: a[7],
            rho_ev: a[8],
        }
    }

    /// Add `scale * rhs` in place.
    #[inline]
    pub fn add_scaled(&mut self, rhs: &Self, scale: f64) {
        for s in 0..NUM_SPECIES {
            self.rho_s[s] += scale * rhs.rho_s[s];
        }
        self.rho_u += scale * rhs.rho_u;
        self.rho_v += scale * rhs.rho_v;
        self.rho_e_tot += scale * rhs.rho_e_tot;
        self.rho_ev += scale * rhs.rho_ev;
    }
}

/// Decoded primitive and thermodynamic state for flux evaluation and MUSCL reconstruction.
#[derive(Debug, Clone, Copy)]
pub struct NoneqPrimVar {
    pub rho_s: [f64; NUM_SPECIES],
    pub y_s: [f64; NUM_SPECIES],
    pub rho: f64,
    pub u: f64,
    pub v: f64,
    pub p: f64,
    pub t: f64,
    pub tv: f64,
    pub e_tot: f64,
    pub h_tot: f64,
    pub e_v: f64,
    pub gamma_f: f64,
    pub a_f: f64,
}

impl NoneqPrimVar {
    /// Construct directly from `(rho_s, u, v, T, T_v)` without Newton inversion.
    #[inline]
    pub fn from_rho_u_v_t_tv(rho_s: [f64; NUM_SPECIES], u: f64, v: f64, t: f64, tv: f64) -> Self {
        let rho = mixture_density(&rho_s).max(1e-30);
        let inv_rho = 1.0 / rho;
        let rho_ev = mixture_rho_ev(&rho_s, tv);
        let rho_e_int = mixture_rho_e_total(&rho_s, t, tv);
        let ke = 0.5 * rho * (u * u + v * v);
        let rho_e_tot = rho_e_int + ke;
        let p = mixture_pressure(&rho_s, t);
        let mut y_s = [0.0; NUM_SPECIES];
        let mut rho_r = 0.0;
        for s in 0..NUM_SPECIES {
            y_s[s] = rho_s[s] * inv_rho;
            rho_r += rho_s[s] * SPECIES_R[s];
        }
        let rho_cv_tr = mixture_rho_cv_tr(&rho_s, t).max(1e-30);
        let gamma_f = 1.0 + rho_r / rho_cv_tr;
        let a_f = (gamma_f * p * inv_rho).max(1.0).sqrt();
        Self {
            rho_s,
            y_s,
            rho,
            u,
            v,
            p,
            t,
            tv,
            e_tot: rho_e_tot * inv_rho,
            h_tot: (rho_e_tot + p) * inv_rho,
            e_v: rho_ev * inv_rho,
            gamma_f,
            a_f,
        }
    }

    /// Convert back to [`NoneqConsVar`].
    #[inline]
    pub fn to_cons(&self) -> NoneqConsVar {
        NoneqConsVar {
            rho_s: self.rho_s,
            rho_u: self.rho * self.u,
            rho_v: self.rho * self.v,
            rho_e_tot: self.rho * self.e_tot,
            rho_ev: self.rho * self.e_v,
        }
    }

    /// Mirror velocity across a wall/axis with unit normal `(nz, nr)` while keeping
    /// all thermodynamic scalars (`rho_s, T, T_v, p, a_f`) unchanged.
    #[inline]
    pub fn mirror_normal(&self, nz: f64, nr: f64) -> Self {
        let un = self.u * nz + self.v * nr;
        let mut g = *self;
        g.u = self.u - 2.0 * un * nz;
        g.v = self.v - 2.0 * un * nr;
        g
    }
}

/// GPU-aware Structure-of-Arrays (SoA) storage for a 2-D structured axisymmetric
/// 5-species 2-T flowfield (including 2-cell halo padding on all sides).
#[derive(Debug, Clone)]
pub struct NoneqFlowSoa {
    pub ni_tot: usize,
    pub nj_tot: usize,
    pub rho_n2: Vec<f64>,
    pub rho_o2: Vec<f64>,
    pub rho_no: Vec<f64>,
    pub rho_n: Vec<f64>,
    pub rho_o: Vec<f64>,
    pub rho_u: Vec<f64>,
    pub rho_v: Vec<f64>,
    pub rho_e_tot: Vec<f64>,
    pub rho_ev: Vec<f64>,
    /// Cached temperatures `(t, tv)` for warm-started Newton inversion.
    pub t: Vec<f64>,
    pub tv: Vec<f64>,
    pub p: Vec<f64>,
    pub a_f: Vec<f64>,
}

impl NoneqFlowSoa {
    /// Allocate uniform state across `ni_tot * nj_tot` cells.
    pub fn from_uniform(ni_tot: usize, nj_tot: usize, u0: NoneqConsVar, t0: f64, tv0: f64) -> Self {
        let n = ni_tot * nj_tot;
        let prim = u0.decode(t0, tv0);
        Self {
            ni_tot,
            nj_tot,
            rho_n2: vec![u0.rho_s[0]; n],
            rho_o2: vec![u0.rho_s[1]; n],
            rho_no: vec![u0.rho_s[2]; n],
            rho_n: vec![u0.rho_s[3]; n],
            rho_o: vec![u0.rho_s[4]; n],
            rho_u: vec![u0.rho_u; n],
            rho_v: vec![u0.rho_v; n],
            rho_e_tot: vec![u0.rho_e_tot; n],
            rho_ev: vec![u0.rho_ev; n],
            t: vec![prim.t; n],
            tv: vec![prim.tv; n],
            p: vec![prim.p; n],
            a_f: vec![prim.a_f; n],
        }
    }

    #[inline]
    pub fn idx(&self, i: usize, j: usize) -> usize {
        j * self.ni_tot + i
    }

    #[inline]
    pub fn get_cons(&self, idx: usize) -> NoneqConsVar {
        NoneqConsVar {
            rho_s: [
                self.rho_n2[idx],
                self.rho_o2[idx],
                self.rho_no[idx],
                self.rho_n[idx],
                self.rho_o[idx],
            ],
            rho_u: self.rho_u[idx],
            rho_v: self.rho_v[idx],
            rho_e_tot: self.rho_e_tot[idx],
            rho_ev: self.rho_ev[idx],
        }
    }

    #[inline]
    pub fn set_cons_and_temps(&mut self, idx: usize, u: NoneqConsVar, t: f64, tv: f64, p: f64, a_f: f64) {
        self.rho_n2[idx] = u.rho_s[0];
        self.rho_o2[idx] = u.rho_s[1];
        self.rho_no[idx] = u.rho_s[2];
        self.rho_n[idx] = u.rho_s[3];
        self.rho_o[idx] = u.rho_s[4];
        self.rho_u[idx] = u.rho_u;
        self.rho_v[idx] = u.rho_v;
        self.rho_e_tot[idx] = u.rho_e_tot;
        self.rho_ev[idx] = u.rho_ev;
        self.t[idx] = t;
        self.tv[idx] = tv;
        self.p[idx] = p;
        self.a_f[idx] = a_f;
    }

    /// Decode primitive state at `idx` using cached `(t[idx], tv[idx])` without Newton solves.
    #[inline]
    pub fn get_prim_cached(&self, idx: usize) -> NoneqPrimVar {
        let rho_s = [
            self.rho_n2[idx],
            self.rho_o2[idx],
            self.rho_no[idx],
            self.rho_n[idx],
            self.rho_o[idx],
        ];
        let rho = mixture_density(&rho_s).max(1e-30);
        let inv_rho = 1.0 / rho;
        let u = self.rho_u[idx] * inv_rho;
        let v = self.rho_v[idx] * inv_rho;
        let p = self.p[idx];
        let t = self.t[idx];
        let tv = self.tv[idx];
        let a_f = self.a_f[idx];
        let mut y_s = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            y_s[s] = rho_s[s] * inv_rho;
        }
        let gamma_f = (a_f * a_f * rho / p.max(1e-30)).clamp(1.01, 2.0);
        NoneqPrimVar {
            rho_s,
            y_s,
            rho,
            u,
            v,
            p,
            t,
            tv,
            e_tot: self.rho_e_tot[idx] * inv_rho,
            h_tot: (self.rho_e_tot[idx] + p) * inv_rho,
            e_v: self.rho_ev[idx] * inv_rho,
            gamma_f,
            a_f,
        }
    }
}
