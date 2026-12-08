//! Allocation-free Structure-of-Arrays (SoA) batch storage and kernels for
//! 5-species two-temperature thermochemical nonequilibrium.
//!
//! Designed for future CubeCL / GPU offload and spatial operator-splitting in
//! `field_efvm_solver`:
//! - Contiguous `f64` columns (no per-cell maps or nested `Vec`s).
//! - Strictly cell-local (`i`-centric) updates with zero `f64` atomics.
//! - Zero heap allocations in every hot-loop kernel (`eval_sources_soa`,
//!   `advance_fixed_soa`, `advance_adaptive_soa`).

use crate::integrator::{advance_adaptive, step_fixed, BathState, IntegratorKind, StepError};
use crate::kinetics::{source_vector_at_temps, NoneqAir5Config};

/// Structure-of-Arrays (SoA) state for `N` cells of 5-species two-temperature
/// reacting air (`N2, O2, NO, N, O`, `T`, `T_v`).
#[derive(Debug, Clone)]
pub struct NoneqAir5Soa {
    pub rho_n2: Vec<f64>,
    pub rho_o2: Vec<f64>,
    pub rho_no: Vec<f64>,
    pub rho_n: Vec<f64>,
    pub rho_o: Vec<f64>,
    pub rho_ev: Vec<f64>,
    pub rho_e: Vec<f64>,
    pub t: Vec<f64>,
    pub tv: Vec<f64>,
    pub p: Vec<f64>,
}

/// Output SoA buffers for [`NoneqAir5Soa::eval_sources_soa`].
#[derive(Debug, Clone)]
pub struct NoneqAir5SourcesSoa {
    pub omega_n2: Vec<f64>,
    pub omega_o2: Vec<f64>,
    pub omega_no: Vec<f64>,
    pub omega_n: Vec<f64>,
    pub omega_o: Vec<f64>,
    pub q_v: Vec<f64>,
}

impl NoneqAir5SourcesSoa {
    /// Allocate zero-initialized source buffers for `len` cells.
    pub fn zeros(len: usize) -> Self {
        Self {
            omega_n2: vec![0.0; len],
            omega_o2: vec![0.0; len],
            omega_no: vec![0.0; len],
            omega_n: vec![0.0; len],
            omega_o: vec![0.0; len],
            q_v: vec![0.0; len],
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.q_v.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.q_v.is_empty()
    }
}

impl NoneqAir5Soa {
    /// Allocate an SoA batch of `len` cells initialized to identical `state`.
    pub fn from_uniform(len: usize, state: BathState) -> Self {
        Self {
            rho_n2: vec![state.rho_s[0]; len],
            rho_o2: vec![state.rho_s[1]; len],
            rho_no: vec![state.rho_s[2]; len],
            rho_n: vec![state.rho_s[3]; len],
            rho_o: vec![state.rho_s[4]; len],
            rho_ev: vec![state.rho_ev; len],
            rho_e: vec![state.rho_e; len],
            t: vec![state.t; len],
            tv: vec![state.tv; len],
            p: vec![state.p; len],
        }
    }

    /// Number of cells in the SoA batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.t.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.t.is_empty()
    }

    /// Read cell `i` into a stack-allocated [`BathState`].
    #[inline]
    pub fn get_cell(&self, i: usize) -> BathState {
        BathState {
            rho_s: [
                self.rho_n2[i],
                self.rho_o2[i],
                self.rho_no[i],
                self.rho_n[i],
                self.rho_o[i],
            ],
            rho_ev: self.rho_ev[i],
            rho_e: self.rho_e[i],
            t: self.t[i],
            tv: self.tv[i],
            p: self.p[i],
        }
    }

    /// Write a [`BathState`] back into cell `i`.
    #[inline]
    pub fn set_cell(&mut self, i: usize, st: BathState) {
        self.rho_n2[i] = st.rho_s[0];
        self.rho_o2[i] = st.rho_s[1];
        self.rho_no[i] = st.rho_s[2];
        self.rho_n[i] = st.rho_s[3];
        self.rho_o[i] = st.rho_s[4];
        self.rho_ev[i] = st.rho_ev;
        self.rho_e[i] = st.rho_e;
        self.t[i] = st.t;
        self.tv[i] = st.tv;
        self.p[i] = st.p;
    }

    /// Evaluate all 6 thermochemical source terms across all cells in place.
    /// Zero heap allocations; cell-independent loop.
    pub fn eval_sources_soa(&self, cfg: &NoneqAir5Config, out: &mut NoneqAir5SourcesSoa) {
        let n = self.len();
        assert_eq!(out.len(), n, "source buffer length mismatch");
        for i in 0..n {
            let rho_s = [
                self.rho_n2[i],
                self.rho_o2[i],
                self.rho_no[i],
                self.rho_n[i],
                self.rho_o[i],
            ];
            let s = source_vector_at_temps(&rho_s, self.t[i], self.tv[i], cfg);
            out.omega_n2[i] = s[0];
            out.omega_o2[i] = s[1];
            out.omega_no[i] = s[2];
            out.omega_n[i] = s[3];
            out.omega_o[i] = s[4];
            out.q_v[i] = s[5];
        }
    }

    /// Advance all cells in place by one fixed stiff step `dt`.
    /// Zero heap allocations; cell-independent loop.
    pub fn advance_fixed_soa(
        &mut self,
        dt: f64,
        cfg: &NoneqAir5Config,
        kind: IntegratorKind,
    ) -> Result<(), (usize, StepError)> {
        let n = self.len();
        for i in 0..n {
            let mut st = self.get_cell(i);
            step_fixed(&mut st, dt, cfg, kind).map_err(|e| (i, e))?;
            self.set_cell(i, st);
        }
        Ok(())
    }

    /// Advance all cells in place over `[0, dt_total]` using adaptive stiff
    /// substepping. Zero heap allocations; cell-independent loop.
    pub fn advance_adaptive_soa(
        &mut self,
        dt_total: f64,
        cfg: &NoneqAir5Config,
        kind: IntegratorKind,
        rtol: f64,
        dt_init: f64,
        max_steps: usize,
    ) -> Result<usize, (usize, StepError)> {
        let n = self.len();
        let mut total_steps = 0usize;
        for i in 0..n {
            let mut st = self.get_cell(i);
            let stats = advance_adaptive(&mut st, dt_total, cfg, kind, rtol, dt_init, max_steps)
                .map_err(|e| (i, e))?;
            self.set_cell(i, st);
            total_steps += stats.accepted_steps;
        }
        Ok(total_steps)
    }
}
