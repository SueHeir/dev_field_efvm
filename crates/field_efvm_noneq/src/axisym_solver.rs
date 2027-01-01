//! 2-D axisymmetric 5-species two-temperature compressible Euler solver
//! with multi-species flux splitting (`AUSM+-up`, `HLLC`, `Rusanov`),
//! positivity-preserving MUSCL reconstruction, point-implicit thermochemical
//! source integration, and exact MPI halo exchange.
//!
//! Also provides [`NoneqAxisymSpherePlugin`], a reusable GRASS plugin wiring
//! the solver into `MeshScheduleSet`.

use grass_app::{App, Plugin};
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

use crate::axisym_mesh::{SphereAxisymMesh, SphereMeshConfig, NG};
use crate::flow_state::{NoneqConsVar, NoneqFlowSoa, NoneqPrimVar, NUM_CONS_VARS};
use crate::flux::{compute_face_flux, flux_rusanov, NoneqFluxKind};
use crate::integrator::{advance_adaptive, AdvanceStats, BathState, IntegratorKind, StepError};
use crate::kinetics::{source_jacobian_conserved, source_vector_at_temps, NoneqAir5Config};
use crate::thermo::{
    elemental_densities, invert_t, invert_tv, mixture_density, mixture_pressure,
    mixture_rho_cv_tr, mixture_rho_e_total, mixture_rho_ev, NUM_SPECIES, SPECIES_R,
};

/// Spatial reconstruction order / slope limiter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoneqLimiter {
    /// 1st-order piecewise constant (monotone, positivity-preserving).
    FirstOrder,
    /// 2nd-order MUSCL with minmod limiter (most robust for hypersonic shocks).
    Minmod,
    /// 2nd-order MUSCL with van Leer harmonic limiter.
    VanLeer,
}

impl NoneqLimiter {
    pub fn name(self) -> &'static str {
        match self {
            Self::FirstOrder => "first_order",
            Self::Minmod => "minmod",
            Self::VanLeer => "van_leer",
        }
    }

    #[inline]
    fn limit(self, dl: f64, dr: f64) -> f64 {
        match self {
            Self::FirstOrder => 0.0,
            Self::Minmod => {
                if dl * dr <= 0.0 {
                    0.0
                } else if dl.abs() < dr.abs() {
                    dl
                } else {
                    dr
                }
            }
            Self::VanLeer => {
                let prod = dl * dr;
                if prod <= 0.0 {
                    0.0
                } else {
                    2.0 * prod / (dl + dr)
                }
            }
        }
    }
}

/// Configuration for the 2-D axisymmetric 5-species 2-T sphere solver.
#[derive(Debug, Clone, Copy)]
pub struct NoneqAxisymConfig {
    pub mesh: SphereMeshConfig,
    pub thermo_kinetics: NoneqAir5Config,
    pub flux: NoneqFluxKind,
    pub limiter: NoneqLimiter,
    /// CFL number for global explicit convective / point-implicit time step.
    pub cfl: f64,
    /// Enable thermochemical source integration (chemistry + V-T relaxation).
    /// Setting `false` runs the exact frozen/ideal-gas control on the same mesh and flux.
    pub enable_sources: bool,
    /// Freestream conserved state.
    pub freestream: NoneqConsVar,
    /// Freestream static temperature `T_inf = T_v,inf` [K].
    pub t_inf: f64,
}

/// Global conservation, positivity, and standoff diagnostics.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoneqDiagnostics {
    pub step: usize,
    pub sim_time: f64,
    pub dt: f64,
    /// Global L2 density residual `sqrt(mean((drho/rho_inf)^2))` over the step.
    pub l2_drho_rel: f64,
    /// Global max relative density change over the step.
    pub linf_drho_rel: f64,
    /// Normalized bow-shock standoff `Delta / R` from half-pressure crossing along stagnation line.
    pub delta_over_r_p50: f64,
    /// Normalized bow-shock standoff `Delta / R` from peak density gradient along stagnation line.
    pub delta_over_r_grad_rho: f64,
    /// Stagnation-cell translational temperature `T` [K].
    pub t_stag: f64,
    /// Stagnation-cell vibrational temperature `T_v` [K].
    pub tv_stag: f64,
    /// Peak translational temperature along stagnation line [K].
    pub t_peak: f64,
    /// Stagnation-cell pressure `p` [Pa].
    pub p_stag: f64,
    /// Stagnation-cell species mass fractions `[N2, O2, NO, N, O]`.
    pub y_stag: [f64; NUM_SPECIES],
    /// Positivity & finiteness diagnostics across all owned cells.
    pub min_rho_s: f64,
    pub min_rho: f64,
    pub min_t: f64,
    pub min_tv: f64,
    pub min_p: f64,
    pub any_nonfinite: bool,
    /// Maximum per-step point-implicit source invariant drift (mass, elem N, elem O, total energy).
    pub max_src_mass_drift: f64,
    pub max_src_elem_n_drift: f64,
    pub max_src_elem_o_drift: f64,
    pub max_src_energy_drift: f64,
    /// Steady-state global boundary flux conservation balance `|sum_bdry F*A| / sum_inflow |F*A|`.
    pub bdry_mass_balance: f64,
    pub bdry_elem_n_balance: f64,
    pub bdry_elem_o_balance: f64,
    pub bdry_energy_balance: f64,
    /// L2 norm of total density across all global cells (for MPI rank-invariance checks).
    pub global_rho_l2: f64,
    /// Cumulative number of fallback calls across all ranks and stages.
    pub fallback_count: usize,
    /// Owned cells with an adaptive error in either stage of the latest step, summed across ranks.
    pub fallback_failed: usize,
    /// Owned cells with an unfinished adaptive advance in either stage of the latest step, summed across ranks.
    pub fallback_unfinished: usize,
    /// Signed mass change from clipping and integration across both stages of the latest step [kg].
    pub fallback_mass_added: f64,
    /// Most recent step with a failed or unfinished fallback, or zero if none.
    pub last_bad_step: usize,
}

/// Per-cell flags for counting a fault only once across both RK stages.
#[derive(Debug, Clone, Copy, Default)]
pub struct FallbackCell {
    failed: bool,
    unfinished: bool,
}

/// Fallback diagnostics for a single solver step and its most recent fault.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FallbackStats {
    pub failed: usize,
    pub unfinished: usize,
    pub mass_added: f64,
    pub last_bad_step: usize,
}

impl FallbackStats {
    /// Reset local totals while retaining the globally agreed last bad step.
    pub fn begin_step(&mut self) {
        *self = Self {
            last_bad_step: self.last_bad_step,
            ..Self::default()
        };
    }

    /// Account for one fallback from the unclipped predictor to the returned state.
    pub fn record(
        &mut self,
        cell: &mut FallbackCell,
        result: Result<AdvanceStats, StepError>,
        rho_in: f64,
        rho_out: f64,
        volume: f64,
    ) {
        self.mass_added += (rho_out - rho_in) * volume;
        match result {
            Err(_) if !cell.failed => {
                cell.failed = true;
                self.failed += 1;
            }
            Ok(stats) if !stats.finished && !cell.unfinished => {
                cell.unfinished = true;
                self.unfinished += 1;
            }
            _ => {}
        }
    }

    /// Sum the step on all ranks, including those without fallback cells.
    pub fn finish_step(&mut self, comm: &CommResource, step: usize) {
        self.failed = comm.all_reduce_sum_f64(self.failed as f64) as usize;
        self.unfinished = comm.all_reduce_sum_f64(self.unfinished as f64) as usize;
        self.mass_added = comm.all_reduce_sum_f64(self.mass_added);
        if self.failed != 0 || self.unfinished != 0 {
            self.last_bad_step = step;
        }
        if comm.rank() == 0 && (self.failed != 0 || self.unfinished != 0 || self.mass_added != 0.0) {
            eprintln!(
                "noneq step={step} fallback_failed={} fallback_unfinished={} fallback_mass_added={:e} kg last_bad_step={}",
                self.failed, self.unfinished, self.mass_added, self.last_bad_step
            );
        }
    }
}

/// Stagnation-line profile sample for plotting and inspection.
#[derive(Debug, Clone, Copy)]
pub struct StagnationSample {
    pub s_over_r: f64,
    pub rho: f64,
    pub p: f64,
    pub t: f64,
    pub tv: f64,
    pub u: f64,
    pub y_s: [f64; NUM_SPECIES],
}

/// 2-D axisymmetric 5-species 2-T finite-volume solver.
#[derive(Debug, Clone)]
pub struct NoneqAxisymSolver {
    pub cfg: NoneqAxisymConfig,
    pub mesh: SphereAxisymMesh,
    pub state: NoneqFlowSoa,
    /// Pre-allocated RHS buffer for owned cells `(ni * nj)` — zero hot-loop allocations.
    rhs: Vec<NoneqConsVar>,
    /// Pre-allocated Stage-0 state buffer for 2-stage SSP-RK2 (owned cells `ni * nj`).
    u_stage0: Vec<NoneqConsVar>,
    /// Pre-allocated cell-local shock-sensor field (`ni_tot * nj_tot`) for carbuncle suppression.
    shock_eta: Vec<f64>,
    /// Pre-allocated MPI send/recv buffers for halo exchange.
    send_lo: Vec<f64>,
    send_hi: Vec<f64>,
    pub step: usize,
    pub sim_time: f64,
    pub last_dt: f64,
    pub max_src_mass_drift: f64,
    pub max_src_elem_n_drift: f64,
    pub max_src_elem_o_drift: f64,
    pub max_src_energy_drift: f64,
    pub total_fallbacks: usize,
    fallback: FallbackStats,
    fallback_cells: Vec<FallbackCell>,
    /// Latest boundary flux balance (computed on each flux sweep).
    bdry_flux_net: NoneqConsVar,
    bdry_flux_in_abs: NoneqConsVar,
}

impl NoneqAxisymSolver {
    /// Construct a new solver initialized to the uniform freestream state.
    pub fn new(cfg: NoneqAxisymConfig, rank: usize, n_ranks: usize) -> Self {
        let mesh = SphereAxisymMesh::new(cfg.mesh, rank, n_ranks);
        let state = NoneqFlowSoa::from_uniform(
            mesh.ni_tot,
            mesh.nj_tot,
            cfg.freestream,
            cfg.t_inf,
            cfg.t_inf,
        );
        let n_cells = mesh.ni * mesh.nj;
        let n_tot = mesh.ni_tot * mesh.nj_tot;
        let halo_len = mesh.ni * NG * (NUM_CONS_VARS + 4);
        Self {
            cfg,
            mesh,
            state,
            rhs: vec![NoneqConsVar::ZERO; n_cells],
            u_stage0: vec![NoneqConsVar::ZERO; n_cells],
            shock_eta: vec![0.0; n_tot],
            send_lo: vec![0.0; halo_len],
            send_hi: vec![0.0; halo_len],
            step: 0,
            sim_time: 0.0,
            last_dt: 0.0,
            max_src_mass_drift: 0.0,
            max_src_elem_n_drift: 0.0,
            max_src_elem_o_drift: 0.0,
            max_src_energy_drift: 0.0,
            total_fallbacks: 0,
            fallback: FallbackStats::default(),
            fallback_cells: vec![FallbackCell::default(); n_cells],
            bdry_flux_net: NoneqConsVar::ZERO,
            bdry_flux_in_abs: NoneqConsVar::ZERO,
        }
    }

    /// Fill physical boundary ghosts and exchange MPI halo slabs along `theta`.
    pub fn fill_boundaries_and_halo(&mut self, comm: &CommResource) {
        let ni = self.mesh.ni;
        let nj = self.mesh.nj;

        // 1. Wall (`i = 0`, `xi = 0`) and supersonic inflow (`i = ni`, `xi = 1`) ghosts
        let fs_u = self.cfg.freestream;
        let fs_p = fs_u.decode(self.cfg.t_inf, self.cfg.t_inf);
        for j in 0..nj {
            let wall_face = self.mesh.face_xi[j * (ni + 1)];
            let (nz, nr) = (wall_face.nz, wall_face.nr);
            for g in 0..NG {
                // Mirror interior cell `g` into ghost cell `NG - 1 - g`
                let src = self.mesh.soa_idx(g, j);
                let dst = (j + NG) * self.mesh.ni_tot + (NG - 1 - g);
                let p_int = self.state.get_prim_cached(src);
                let p_mir = p_int.mirror_normal(nz, nr);
                self.state
                    .set_cons_and_temps(dst, p_mir.to_cons(), p_mir.t, p_mir.tv, p_mir.p, p_mir.a_f);

                // Outer supersonic inflow ghost
                let dst_hi = (j + NG) * self.mesh.ni_tot + (ni + NG + g);
                self.state.set_cons_and_temps(
                    dst_hi, fs_u, fs_p.t, fs_p.tv, fs_p.p, fs_p.a_f,
                );
            }
        }

        // 2. Physical `theta` boundaries (axis on rank 0, supersonic outflow on last rank)
        if self.mesh.has_axis_boundary() {
            for i in 0..ni {
                for g in 0..NG {
                    let src = self.mesh.soa_idx(i, g);
                    let dst = (NG - 1 - g) * self.mesh.ni_tot + (i + NG);
                    let mut u = self.state.get_cons(src);
                    // Axis symmetry at r = 0: reflect radial momentum rho_v
                    u.rho_v = -u.rho_v;
                    self.state.set_cons_and_temps(
                        dst,
                        u,
                        self.state.t[src],
                        self.state.tv[src],
                        self.state.p[src],
                        self.state.a_f[src],
                    );
                }
            }
        }
        if self.mesh.has_outflow_boundary() {
            for i in 0..ni {
                let src = self.mesh.soa_idx(i, nj - 1);
                let u = self.state.get_cons(src);
                let (t, tv, p, af) = (
                    self.state.t[src],
                    self.state.tv[src],
                    self.state.p[src],
                    self.state.a_f[src],
                );
                for g in 0..NG {
                    let dst = (nj + NG + g) * self.mesh.ni_tot + (i + NG);
                    self.state.set_cons_and_temps(dst, u, t, tv, p, af);
                }
            }
        }

        // 3. MPI halo exchange across `theta` seams (red-black / even-odd ordering -> deadlock-free)
        if comm.size() > 1 {
            let rank = comm.rank();
            let n_ranks = comm.size();
            let stride = NUM_CONS_VARS + 4;

            // Pack left-edge owned columns j in 0..NG (to send to rank - 1)
            if rank > 0 {
                let mut k = 0;
                for g in 0..NG {
                    for i in 0..ni {
                        let idx = self.mesh.soa_idx(i, g);
                        let arr = self.state.get_cons(idx).to_array();
                        self.send_lo[k..k + NUM_CONS_VARS].copy_from_slice(&arr);
                        self.send_lo[k + NUM_CONS_VARS] = self.state.t[idx];
                        self.send_lo[k + NUM_CONS_VARS + 1] = self.state.tv[idx];
                        self.send_lo[k + NUM_CONS_VARS + 2] = self.state.p[idx];
                        self.send_lo[k + NUM_CONS_VARS + 3] = self.state.a_f[idx];
                        k += stride;
                    }
                }
            }
            // Pack right-edge owned columns j in (nj - NG)..nj (to send to rank + 1)
            if rank + 1 < n_ranks {
                let mut k = 0;
                for g in 0..NG {
                    for i in 0..ni {
                        let idx = self.mesh.soa_idx(i, nj - NG + g);
                        let arr = self.state.get_cons(idx).to_array();
                        self.send_hi[k..k + NUM_CONS_VARS].copy_from_slice(&arr);
                        self.send_hi[k + NUM_CONS_VARS] = self.state.t[idx];
                        self.send_hi[k + NUM_CONS_VARS + 1] = self.state.tv[idx];
                        self.send_hi[k + NUM_CONS_VARS + 2] = self.state.p[idx];
                        self.send_hi[k + NUM_CONS_VARS + 3] = self.state.a_f[idx];
                        k += stride;
                    }
                }
            }

            // Phase A: exchange across seams (even -> even+1) and (even+1 -> even)
            // Phase B: exchange across seams (odd -> odd+1) and (odd+1 -> odd)
            for phase in 0..2 {
                if rank % 2 == phase {
                    if rank + 1 < n_ranks {
                        comm.send_f64(rank + 1, &self.send_hi);
                        let recv_hi = comm.recv_f64(rank + 1);
                        let mut k = 0;
                        for g in 0..NG {
                            for i in 0..ni {
                                let dst = (nj + NG + g) * self.mesh.ni_tot + (i + NG);
                                let u = NoneqConsVar::from_slice(&recv_hi[k..k + NUM_CONS_VARS]);
                                self.state.set_cons_and_temps(
                                    dst,
                                    u,
                                    recv_hi[k + NUM_CONS_VARS],
                                    recv_hi[k + NUM_CONS_VARS + 1],
                                    recv_hi[k + NUM_CONS_VARS + 2],
                                    recv_hi[k + NUM_CONS_VARS + 3],
                                );
                                k += stride;
                            }
                        }
                    }
                } else if rank > 0 {
                    let recv_lo = comm.recv_f64(rank - 1);
                    comm.send_f64(rank - 1, &self.send_lo);
                    let mut k = 0;
                    for g in 0..NG {
                        for i in 0..ni {
                            let dst = g * self.mesh.ni_tot + (i + NG);
                            let u = NoneqConsVar::from_slice(&recv_lo[k..k + NUM_CONS_VARS]);
                            self.state.set_cons_and_temps(
                                dst,
                                u,
                                recv_lo[k + NUM_CONS_VARS],
                                recv_lo[k + NUM_CONS_VARS + 1],
                                recv_lo[k + NUM_CONS_VARS + 2],
                                recv_lo[k + NUM_CONS_VARS + 3],
                            );
                            k += stride;
                        }
                    }
                }
            }
        }

        // 4. Fill corner-halo pressures (exact mirror at wall, freestream at outer inflow)
        //    so the cell-local shock sensor has identical stencils across MPI seams.
        for j_soa in [NG - 1, nj + NG] {
            let wall_src = j_soa * self.mesh.ni_tot + NG;
            let wall_dst = j_soa * self.mesh.ni_tot + (NG - 1);
            self.state.p[wall_dst] = self.state.p[wall_src];
            let out_dst = j_soa * self.mesh.ni_tot + (ni + NG);
            self.state.p[out_dst] = fs_p.p;
        }
    }

    /// Compute global CFL time step across all ranks (exact associative `min`).
    ///
    /// # Panics
    /// On every rank, if any owned cell has a non-finite or non-positive state.
    pub fn compute_cfl_dt(&self, comm: &CommResource) -> f64 {
        let ni = self.mesh.ni;
        let nj = self.mesh.nj;
        let mut lambda_max = 0.0_f64;
        let mut unusable = None;

        for j in 0..nj {
            for i in 0..ni {
                let sidx = self.mesh.soa_idx(i, j);
                let rho = self.state.rho_n2[sidx]
                    + self.state.rho_o2[sidx]
                    + self.state.rho_no[sidx]
                    + self.state.rho_n[sidx]
                    + self.state.rho_o[sidx];
                let u = self.state.rho_u[sidx] / rho;
                let v = self.state.rho_v[sidx] / rho;
                let a = self.state.a_f[sidx];

                let f_xlo = &self.mesh.face_xi[j * (ni + 1) + i];
                let f_xhi = &self.mesh.face_xi[j * (ni + 1) + i + 1];
                let f_tlo = &self.mesh.face_th[j * ni + i];
                let f_thi = &self.mesh.face_th[(j + 1) * ni + i];

                let mut sum_s = 0.0;
                for f in [f_xlo, f_xhi, f_tlo, f_thi] {
                    if f.area > 0.0 {
                        let un = (u * f.nz + v * f.nr).abs();
                        sum_s += (un + a) * f.area;
                    }
                }
                let cid = self.mesh.cell_id(i, j);
                let lam = 0.5 * sum_s / self.mesh.vol[cid];
                if rho > 0.0 && a > 0.0 && lam.is_finite() {
                    lambda_max = lambda_max.max(lam);
                } else {
                    unusable.get_or_insert((i, j, rho, a));
                }
            }
        }

        // A negative step carries a failure on any rank through the same reduction.
        let dt_local = if unusable.is_some() { -1.0 } else { self.cfg.cfl / lambda_max };
        let dt = comm.all_reduce_min_f64(dt_local);
        if let Some((i, j, rho, a)) = unusable {
            panic!(
                "no CFL time step: owned cell ({i}, {j}) on rank {} has a non-finite or \
                 non-positive state (rho = {rho:e}, sound speed = {a:e})",
                comm.rank(),
            );
        }
        assert!(
            dt > 0.0,
            "no CFL time step: another rank owns a cell with a non-finite or non-positive state",
        );
        dt
    }

    /// Reconstruct left/right primitive states at a face from 4-point stencil
    /// `(im2, im1, ip0, ip1)` with positivity guarding and optional shock-sensor
    /// slope damping `slope_scale in [0, 1]`.
    #[inline]
    fn reconstruct_pair(
        &self,
        im2: usize,
        im1: usize,
        ip0: usize,
        ip1: usize,
        slope_scale: f64,
    ) -> (NoneqPrimVar, NoneqPrimVar) {
        let p_m1 = self.state.get_prim_cached(im1);
        let p_p0 = self.state.get_prim_cached(ip0);
        if slope_scale <= 0.0 || self.cfg.limiter == NoneqLimiter::FirstOrder {
            return (p_m1, p_p0);
        }
        let p_m2 = self.state.get_prim_cached(im2);
        let p_p1 = self.state.get_prim_cached(ip1);
        let lim = self.cfg.limiter;
        let half_s = 0.5 * slope_scale;

        // Reconstruct (rho_s, u, v, T, T_v)
        let mut rho_l = [0.0; NUM_SPECIES];
        let mut rho_r = [0.0; NUM_SPECIES];
        for s in 0..NUM_SPECIES {
            let sl = half_s * lim.limit(p_m1.rho_s[s] - p_m2.rho_s[s], p_p0.rho_s[s] - p_m1.rho_s[s]);
            let sr = half_s * lim.limit(p_p0.rho_s[s] - p_m1.rho_s[s], p_p1.rho_s[s] - p_p0.rho_s[s]);
            rho_l[s] = (p_m1.rho_s[s] + sl).max(0.0);
            rho_r[s] = (p_p0.rho_s[s] - sr).max(0.0);
        }
        let u_l = p_m1.u + half_s * lim.limit(p_m1.u - p_m2.u, p_p0.u - p_m1.u);
        let u_r = p_p0.u - half_s * lim.limit(p_p0.u - p_m1.u, p_p1.u - p_p0.u);
        let v_l = p_m1.v + half_s * lim.limit(p_m1.v - p_m2.v, p_p0.v - p_m1.v);
        let v_r = p_p0.v - half_s * lim.limit(p_p0.v - p_m1.v, p_p1.v - p_p0.v);
        let t_l = (p_m1.t + half_s * lim.limit(p_m1.t - p_m2.t, p_p0.t - p_m1.t)).max(50.0);
        let t_r = (p_p0.t - half_s * lim.limit(p_p0.t - p_m1.t, p_p1.t - p_p0.t)).max(50.0);
        let tv_l = (p_m1.tv + half_s * lim.limit(p_m1.tv - p_m2.tv, p_p0.tv - p_m1.tv)).max(50.0);
        let tv_r = (p_p0.tv - half_s * lim.limit(p_p0.tv - p_m1.tv, p_p1.tv - p_p0.tv)).max(50.0);

        let left = if mixture_density(&rho_l) > 1e-20 {
            NoneqPrimVar::from_rho_u_v_t_tv(rho_l, u_l, v_l, t_l, tv_l)
        } else {
            p_m1
        };
        let right = if mixture_density(&rho_r) > 1e-20 {
            NoneqPrimVar::from_rho_u_v_t_tv(rho_r, u_r, v_r, t_r, tv_r)
        } else {
            p_p0
        };
        (left, right)
    }

    /// Assemble inviscid flux divergence + axisymmetric hoop-pressure source into `self.rhs`.
    pub fn assemble_inviscid_rhs(&mut self) {
        let ni = self.mesh.ni;
        let nj = self.mesh.nj;
        let ni_tot = self.mesh.ni_tot;
        let flux_kind = self.cfg.flux;

        for r in &mut self.rhs {
            *r = NoneqConsVar::ZERO;
        }
        let mut bdry_net = NoneqConsVar::ZERO;
        let mut bdry_in_abs = NoneqConsVar::ZERO;

        // Compute cell-local pressure-jump shock sensor for carbuncle suppression
        // in AUSM+-up / HLLC (0 in smooth flow, 1 across strong shocks; exact MPI invariance).
        let use_shock_blend = flux_kind != NoneqFluxKind::Rusanov;
        if use_shock_blend {
            let nj_tot = self.mesh.nj_tot;
            for j_soa in (NG - 1)..(nj_tot - (NG - 1)) {
                for i_soa in (NG - 1)..(ni_tot - (NG - 1)) {
                    let idx = j_soa * ni_tot + i_soa;
                    let p_c = self.state.p[idx].max(1e-30);
                    let mut max_jump = 0.0_f64;
                    for nb in [idx - 1, idx + 1, idx - ni_tot, idx + ni_tot] {
                        let p_n = self.state.p[nb].max(1e-30);
                        let j_val = (p_n - p_c).abs() / (p_n + p_c);
                        if j_val > max_jump {
                            max_jump = j_val;
                        }
                    }
                    self.shock_eta[idx] = ((max_jump - 0.15) / 0.35).clamp(0.0, 1.0);
                }
            }
        }

        // 1. `xi`-faces (index `i` in `0..=ni`, normal points from `i-1` to `i`)
        for j in 0..nj {
            let j_soa = j + NG;
            for i in 0..=ni {
                let face = self.mesh.face_xi[j * (ni + 1) + i];
                if face.area == 0.0 {
                    continue;
                }
                let i_soa = i + NG;
                let im2 = j_soa * ni_tot + (i_soa - 2);
                let im1 = j_soa * ni_tot + (i_soa - 1);
                let ip0 = j_soa * ni_tot + i_soa;
                let ip1 = j_soa * ni_tot + (i_soa + 1);
                // Use exact 1st-order mirror on wall face `i == 0` so wall mass flux == 0 identically,
                // and smoothly damp MUSCL slopes inside strong shocks to eliminate Mach-17+ oscillations.
                let blend = if use_shock_blend {
                    self.shock_eta[im1].max(self.shock_eta[ip0])
                } else {
                    0.0
                };
                let slope_scale = if i == 0 || i == ni { 0.0 } else { 1.0 - blend };
                let (left, right) = self.reconstruct_pair(im2, im1, ip0, ip1, slope_scale);
                let mut flx = compute_face_flux(&left, &right, face.nz, face.nr, flux_kind);
                if blend > 0.0 {
                    let f_rus = flux_rusanov(&left, &right, face.nz, face.nr);
                    flx = blend_flux(&flx, &f_rus, blend);
                }
                let a = face.area;

                if i > 0 {
                    let cid_l = j * ni + (i - 1);
                    let inv_v = 1.0 / self.mesh.vol[cid_l];
                    self.rhs[cid_l].add_scaled(&flx, -a * inv_v);
                } else {
                    // Wall face (outward from domain is -face): net outward flux -= flx * a
                    bdry_net.add_scaled(&flx, -a);
                }
                if i < ni {
                    let cid_r = j * ni + i;
                    let inv_v = 1.0 / self.mesh.vol[cid_r];
                    self.rhs[cid_r].add_scaled(&flx, a * inv_v);
                } else {
                    // Outer inflow face (outward from domain is +face): net outward flux += flx * a
                    bdry_net.add_scaled(&flx, a);
                    for s in 0..NUM_SPECIES {
                        bdry_in_abs.rho_s[s] += (flx.rho_s[s] * a).abs();
                    }
                    bdry_in_abs.rho_e_tot += (flx.rho_e_tot * a).abs();
                }
            }
        }

        // 2. `theta`-faces (index `j` in `0..=nj`, normal points from `j-1` to `j`)
        for j in 0..=nj {
            let j_soa = j + NG;
            let is_phys_bdry =
                (j == 0 && self.mesh.has_axis_boundary()) || (j == nj && self.mesh.has_outflow_boundary());
            for i in 0..ni {
                let face = self.mesh.face_th[j * ni + i];
                if face.area == 0.0 {
                    continue;
                }
                let i_soa = i + NG;
                let jm2 = (j_soa - 2) * ni_tot + i_soa;
                let jm1 = (j_soa - 1) * ni_tot + i_soa;
                let jp0 = j_soa * ni_tot + i_soa;
                let jp1 = (j_soa + 1) * ni_tot + i_soa;
                let blend = if use_shock_blend {
                    self.shock_eta[jm1].max(self.shock_eta[jp0])
                } else {
                    0.0
                };
                let slope_scale = if is_phys_bdry { 0.0 } else { 1.0 - blend };
                let (left, right) = self.reconstruct_pair(jm2, jm1, jp0, jp1, slope_scale);
                let mut flx = compute_face_flux(&left, &right, face.nz, face.nr, flux_kind);
                if blend > 0.0 {
                    let f_rus = flux_rusanov(&left, &right, face.nz, face.nr);
                    flx = blend_flux(&flx, &f_rus, blend);
                }
                let a = face.area;

                if j > 0 {
                    let cid_l = (j - 1) * ni + i;
                    let inv_v = 1.0 / self.mesh.vol[cid_l];
                    self.rhs[cid_l].add_scaled(&flx, -a * inv_v);
                }
                if j < nj {
                    let cid_r = j * ni + i;
                    let inv_v = 1.0 / self.mesh.vol[cid_r];
                    self.rhs[cid_r].add_scaled(&flx, a * inv_v);
                } else if self.mesh.has_outflow_boundary() {
                    // Supersonic outflow boundary (outward from domain is +face)
                    bdry_net.add_scaled(&flx, a);
                }
            }
        }

        // 3. Axisymmetric hoop-pressure source `+p / r_pappus` on radial momentum `rho_v`
        for j in 0..nj {
            for i in 0..ni {
                let cid = j * ni + i;
                let sidx = self.mesh.soa_idx(i, j);
                self.rhs[cid].rho_v += self.state.p[sidx] * self.mesh.hoop_inv_r[cid];
            }
        }

        self.bdry_flux_net = bdry_net;
        self.bdry_flux_in_abs = bdry_in_abs;
    }

    /// Advance the flowfield by one 2-stage SSP-RK2 (Heun) point-implicit step
    /// and return `(dt, l2_drho_rel, linf_drho_rel)`.
    pub fn step_once(&mut self, comm: &CommResource) -> (f64, f64, f64) {
        let ni = self.mesh.ni;
        let nj = self.mesh.nj;

        self.fallback.begin_step();
        self.fallback_cells.fill(FallbackCell::default());

        // ── Stage 1: U^(1) = U^n + (I - dt * J^n)^(-1) * dt * (R(U^n) + S(U^n)) ──
        self.fill_boundaries_and_halo(comm);
        let dt = self.compute_cfl_dt(comm);
        self.assemble_inviscid_rhs();

        for j in 0..nj {
            for i in 0..ni {
                let cid = j * ni + i;
                let sidx = self.mesh.soa_idx(i, j);
                let u_n = self.state.get_cons(sidx);
                self.u_stage0[cid] = u_n;
                let rhs = self.rhs[cid];
                let t_old = self.state.t[sidx];
                let tv_old = self.state.tv[sidx];

                let mut u_exp1 = u_n;
                u_exp1.add_scaled(&rhs, dt);

                let u_1 = if !self.cfg.enable_sources {
                    u_exp1
                } else {
                    self.point_implicit_cell_update(cid, u_n, u_exp1, dt, t_old, tv_old)
                };

                let prim = u_1.decode(t_old, tv_old);
                self.state.set_cons_and_temps(
                    sidx, u_1, prim.t, prim.tv, prim.p, prim.a_f,
                );
            }
        }

        // ── Stage 2: U^(n+1) = U^(1) + (I - 0.5*dt*J^(1))^(-1) * [U_exp2 - U^(1) + 0.5*dt*S(U^(1))] ──
        // where U_exp2 = 0.5 * U^n + 0.5 * (U^(1) + dt * R(U^(1))).
        self.fill_boundaries_and_halo(comm);
        self.assemble_inviscid_rhs();

        let rho_inf = self.cfg.freestream.rho().max(1e-30);
        let mut sum_drho_sq = 0.0_f64;
        let mut max_drho_rel = 0.0_f64;

        for j in 0..nj {
            for i in 0..ni {
                let cid = j * ni + i;
                let sidx = self.mesh.soa_idx(i, j);
                let u_n = self.u_stage0[cid];
                let u_1 = self.state.get_cons(sidx);
                let rhs1 = self.rhs[cid];
                let t_1 = self.state.t[sidx];
                let tv_1 = self.state.tv[sidx];

                let mut u_exp2 = NoneqConsVar::ZERO;
                for s in 0..NUM_SPECIES {
                    u_exp2.rho_s[s] = 0.5 * (u_n.rho_s[s] + u_1.rho_s[s] + dt * rhs1.rho_s[s]);
                }
                u_exp2.rho_u = 0.5 * (u_n.rho_u + u_1.rho_u + dt * rhs1.rho_u);
                u_exp2.rho_v = 0.5 * (u_n.rho_v + u_1.rho_v + dt * rhs1.rho_v);
                u_exp2.rho_e_tot = 0.5 * (u_n.rho_e_tot + u_1.rho_e_tot + dt * rhs1.rho_e_tot);
                u_exp2.rho_ev = 0.5 * (u_n.rho_ev + u_1.rho_ev + dt * rhs1.rho_ev);

                let u_new = if !self.cfg.enable_sources {
                    u_exp2
                } else {
                    self.point_implicit_cell_update(cid, u_1, u_exp2, 0.5 * dt, t_1, tv_1)
                };

                let prim = u_new.decode(t_1, tv_1);
                self.state.set_cons_and_temps(
                    sidx, u_new, prim.t, prim.tv, prim.p, prim.a_f,
                );

                let drho_rel = (u_new.rho() - u_n.rho()).abs() / rho_inf;
                sum_drho_sq += drho_rel * drho_rel;
                if drho_rel > max_drho_rel {
                    max_drho_rel = drho_rel;
                }
            }
        }

        self.step += 1;
        self.fallback.finish_step(comm, self.step);
        self.sim_time += dt;
        self.last_dt = dt;

        let global_sum_sq = comm.all_reduce_sum_f64(sum_drho_sq);
        let global_n = (self.cfg.mesh.ni * self.cfg.mesh.nj_global) as f64;
        let l2_drho_rel = (global_sum_sq / global_n).sqrt();
        let linf_drho_rel = -comm.all_reduce_min_f64(-max_drho_rel);

        (dt, l2_drho_rel, linf_drho_rel)
    }

    /// Cell-local coupled point-implicit thermochemical update:
    ///   `(I - dt_src * J(U_base)) (U_new - U_base) = (U_exp - U_base) + dt_src * S(U_base)`
    /// with automatic positivity-preserving adaptive stiff fallback if a large
    /// transient step would undershoot a trace species density or internal energy.
    fn point_implicit_cell_update(
        &mut self,
        cid: usize,
        u_old: NoneqConsVar,
        u_exp: NoneqConsVar,
        dt: f64,
        t_old: f64,
        tv_old: f64,
    ) -> NoneqConsVar {
        // Momentum & total energy update explicitly (sources do not alter momentum or total energy)
        let rho_u_new = u_exp.rho_u;
        let rho_v_new = u_exp.rho_v;
        let rho_e_tot_new = u_exp.rho_e_tot;

        let u6 = [
            u_old.rho_s[0],
            u_old.rho_s[1],
            u_old.rho_s[2],
            u_old.rho_s[3],
            u_old.rho_s[4],
            u_old.rho_ev,
        ];
        let rho_e_int_old = u_old.rho_e_internal();
        let s0 = source_vector_at_temps(&u_old.rho_s, t_old, tv_old, &self.cfg.thermo_kinetics);
        let mut jac = source_jacobian_conserved(
            &u6,
            &s0,
            rho_e_int_old,
            t_old,
            tv_old,
            &self.cfg.thermo_kinetics,
        );
        // Project out finite-difference round-off from the exact elemental N/O
        // (and therefore total mass) stoichiometric nullspace of J = dS/dU.
        for col in 0..6 {
            let mut rn = 0.0;
            let mut ro = 0.0;
            for s in 0..NUM_SPECIES {
                let c = jac[s][col] * crate::thermo::INV_MOLAR_MASS[s];
                rn += crate::thermo::ELEM_N[s] * c;
                ro += crate::thermo::ELEM_O[s] * c;
            }
            jac[3][col] -= rn * crate::thermo::M_ATOM_N;
            jac[4][col] -= ro * crate::thermo::M_ATOM_O;
        }

        let mut a = [[0.0; 6]; 6];
        for r in 0..6 {
            for c in 0..6 {
                a[r][c] = if r == c { 1.0 } else { 0.0 } - dt * jac[r][c];
            }
        }
        let b = [
            (u_exp.rho_s[0] - u_old.rho_s[0]) + dt * s0[0],
            (u_exp.rho_s[1] - u_old.rho_s[1]) + dt * s0[1],
            (u_exp.rho_s[2] - u_old.rho_s[2]) + dt * s0[2],
            (u_exp.rho_s[3] - u_old.rho_s[3]) + dt * s0[3],
            (u_exp.rho_s[4] - u_old.rho_s[4]) + dt * s0[4],
            (u_exp.rho_ev - u_old.rho_ev) + dt * s0[5],
        ];

        if let Some(du) = solve_6x6(&a, &b) {
            let mut rho_s_new = [0.0; NUM_SPECIES];
            let mut ok = true;
            for s in 0..NUM_SPECIES {
                let val = u_old.rho_s[s] + du[s];
                if !val.is_finite() || val < -1e-15 * u_old.rho().max(1e-12) {
                    ok = false;
                }
                rho_s_new[s] = val.max(0.0);
            }
            let rho_ev_new = u_old.rho_ev + du[5];
            let rho_new = mixture_density(&rho_s_new);
            let ke_new = 0.5 * (rho_u_new * rho_u_new + rho_v_new * rho_v_new) / rho_new.max(1e-30);
            let rho_e_int_new = rho_e_tot_new - ke_new;

            if ok && rho_new > 1e-20 && rho_ev_new.is_finite() && rho_ev_new >= -1e-12 * rho_e_int_new.abs().max(1.0) {
                let rho_ev_clamped = rho_ev_new.max(0.0);
                // Check temperature validity
                let tv_c = invert_tv(&rho_s_new, rho_ev_clamped, tv_old);
                let t_c = invert_t(&rho_s_new, rho_e_int_new - rho_ev_clamped, t_old);
                if t_c.is_finite()
                    && tv_c.is_finite()
                    && (50.0..=30_000.0).contains(&t_c)
                    && tv_c >= 50.0
                {
                    // Track exact source invariant conservation vs explicit convective predictor
                    let rho_exp = u_exp.rho().max(1e-30);
                    let mass_drift = (rho_new - rho_exp).abs() / rho_exp;
                    let (n_exp, o_exp) = elemental_densities(&u_exp.rho_s);
                    let (n_new, o_new) = elemental_densities(&rho_s_new);
                    let dn = (n_new - n_exp).abs() / n_exp.max(1e-30);
                    let do_ = (o_new - o_exp).abs() / o_exp.max(1e-30);
                    let e_check = mixture_rho_e_total(&rho_s_new, t_c, tv_c);
                    let de = (e_check - rho_e_int_new).abs() / rho_e_int_new.abs().max(1.0);
                    if mass_drift > self.max_src_mass_drift {
                        self.max_src_mass_drift = mass_drift;
                    }
                    if dn > self.max_src_elem_n_drift {
                        self.max_src_elem_n_drift = dn;
                    }
                    if do_ > self.max_src_elem_o_drift {
                        self.max_src_elem_o_drift = do_;
                    }
                    if de > self.max_src_energy_drift {
                        self.max_src_energy_drift = de;
                    }

                    return NoneqConsVar {
                        rho_s: rho_s_new,
                        rho_u: rho_u_new,
                        rho_v: rho_v_new,
                        rho_e_tot: rho_e_tot_new,
                        rho_ev: rho_ev_clamped,
                    };
                }
            }
        }

        // Positivity-preserving adaptive operator-split fallback on this cell
        self.total_fallbacks += 1;
        let mut rho_s_exp = u_exp.rho_s;
        for s in 0..NUM_SPECIES {
            if rho_s_exp[s] < 0.0 {
                rho_s_exp[s] = 0.0;
            }
        }
        let rho_exp = mixture_density(&rho_s_exp).max(1e-30);
        let ke_exp = 0.5 * (rho_u_new * rho_u_new + rho_v_new * rho_v_new) / rho_exp;
        let rho_e_int_exp = rho_e_tot_new - ke_exp;
        let rho_ev_exp = u_exp.rho_ev.max(0.0);
        let tv_exp = invert_tv(&rho_s_exp, rho_ev_exp, tv_old);
        let t_exp = invert_t(&rho_s_exp, rho_e_int_exp - rho_ev_exp, t_old);
        let mut bath = BathState {
            rho_s: rho_s_exp,
            rho_ev: mixture_rho_ev(&rho_s_exp, tv_exp),
            rho_e: rho_e_int_exp,
            t: t_exp,
            tv: tv_exp,
            p: mixture_pressure(&rho_s_exp, t_exp),
        };
        let result = advance_adaptive(
            &mut bath,
            dt,
            &self.cfg.thermo_kinetics,
            IntegratorKind::PointImplicitEuler,
            1e-4,
            (dt * 0.25).max(1e-12),
            500,
        );
        self.fallback.record(
            &mut self.fallback_cells[cid],
            result,
            u_exp.rho(),
            bath.density(),
            self.mesh.vol[cid],
        );
        NoneqConsVar {
            rho_s: bath.rho_s,
            rho_u: rho_u_new,
            rho_v: rho_v_new,
            rho_e_tot: rho_e_tot_new,
            rho_ev: bath.rho_ev,
        }
    }

    /// Extract stagnation-line (`j_global = 0`) profile on rank 0.
    pub fn stagnation_profile(&self) -> Vec<StagnationSample> {
        if !self.mesh.has_axis_boundary() {
            return Vec::new();
        }
        let r_body = self.cfg.mesh.radius;
        let mut out = Vec::with_capacity(self.mesh.ni);
        for i in 0..self.mesh.ni {
            let cid = self.mesh.cell_id(i, 0);
            let sidx = self.mesh.soa_idx(i, 0);
            let prim = self.state.get_prim_cached(sidx);
            let z = self.mesh.centroid_z[cid];
            let r = self.mesh.centroid_r[cid];
            let s_over_r = ((z * z + r * r).sqrt() - r_body) / r_body;
            out.push(StagnationSample {
                s_over_r,
                rho: prim.rho,
                p: prim.p,
                t: prim.t,
                tv: prim.tv,
                u: prim.u,
                y_s: prim.y_s,
            });
        }
        out
    }

    /// Compute full global diagnostics across all MPI ranks.
    pub fn diagnostics(&self, comm: &CommResource, l2_drho_rel: f64, linf_drho_rel: f64) -> NoneqDiagnostics {
        let ni = self.mesh.ni;
        let nj = self.mesh.nj;

        let mut min_rho_s = f64::INFINITY;
        let mut min_rho = f64::INFINITY;
        let mut min_t = f64::INFINITY;
        let mut min_tv = f64::INFINITY;
        let mut min_p = f64::INFINITY;
        let mut nonfinite = 0.0_f64;
        let mut sum_rho_sq = 0.0_f64;

        for j in 0..nj {
            for i in 0..ni {
                let sidx = self.mesh.soa_idx(i, j);
                let u = self.state.get_cons(sidx);
                let rho = u.rho();
                let t = self.state.t[sidx];
                let tv = self.state.tv[sidx];
                let p = self.state.p[sidx];
                for &rs in &u.rho_s {
                    if !rs.is_finite() {
                        nonfinite = 1.0;
                    }
                    if rs < min_rho_s {
                        min_rho_s = rs;
                    }
                }
                if !rho.is_finite() || !t.is_finite() || !tv.is_finite() || !p.is_finite() {
                    nonfinite = 1.0;
                }
                if rho < min_rho {
                    min_rho = rho;
                }
                if t < min_t {
                    min_t = t;
                }
                if tv < min_tv {
                    min_tv = tv;
                }
                if p < min_p {
                    min_p = p;
                }
                sum_rho_sq += rho * rho;
            }
        }

        // Global reductions
        let g_min_rho_s = comm.all_reduce_min_f64(min_rho_s);
        let g_min_rho = comm.all_reduce_min_f64(min_rho);
        let g_min_t = comm.all_reduce_min_f64(min_t);
        let g_min_tv = comm.all_reduce_min_f64(min_tv);
        let g_min_p = comm.all_reduce_min_f64(min_p);
        let g_nonfinite = comm.all_reduce_sum_f64(nonfinite) > 0.0;
        let g_rho_l2 = (comm.all_reduce_sum_f64(sum_rho_sq)
            / ((self.cfg.mesh.ni * self.cfg.mesh.nj_global) as f64))
            .sqrt();

        let g_src_mass = -comm.all_reduce_min_f64(-self.max_src_mass_drift);
        let g_src_n = -comm.all_reduce_min_f64(-self.max_src_elem_n_drift);
        let g_src_o = -comm.all_reduce_min_f64(-self.max_src_elem_o_drift);
        let g_src_e = -comm.all_reduce_min_f64(-self.max_src_energy_drift);
        let g_fallbacks = comm.all_reduce_sum_f64(self.total_fallbacks as f64) as usize;
        if comm.rank() == 0
            && self.fallback.last_bad_step != 0
            && self.fallback.last_bad_step < self.step
        {
            eprintln!(
                "noneq step={} fallback_count={g_fallbacks} last_bad_step={}",
                self.step, self.fallback.last_bad_step
            );
        }

        // Global boundary flux conservation balance
        let net_mass = comm.all_reduce_sum_f64(self.bdry_flux_net.rho());
        let in_mass = comm.all_reduce_sum_f64(self.bdry_flux_in_abs.rho()).max(1e-30);
        let (net_n_loc, net_o_loc) = self.bdry_flux_net.elemental_densities();
        let (in_n_loc, in_o_loc) = self.bdry_flux_in_abs.elemental_densities();
        let net_n = comm.all_reduce_sum_f64(net_n_loc);
        let in_n = comm.all_reduce_sum_f64(in_n_loc).max(1e-30);
        let net_o = comm.all_reduce_sum_f64(net_o_loc);
        let in_o = comm.all_reduce_sum_f64(in_o_loc).max(1e-30);
        let net_e = comm.all_reduce_sum_f64(self.bdry_flux_net.rho_e_tot);
        let in_e = comm.all_reduce_sum_f64(self.bdry_flux_in_abs.rho_e_tot).max(1e-30);

        // Stagnation-line standoff & stagnation values (computed on rank 0, broadcast via sum)
        let mut d_p50 = 0.0;
        let mut d_grad = 0.0;
        let mut t_stag = 0.0;
        let mut tv_stag = 0.0;
        let mut t_peak = 0.0;
        let mut p_stag = 0.0;
        let mut y_stag = [0.0; NUM_SPECIES];

        if self.mesh.has_axis_boundary() {
            let prof = self.stagnation_profile();
            if !prof.is_empty() {
                t_stag = prof[0].t;
                tv_stag = prof[0].tv;
                p_stag = prof[0].p;
                y_stag = prof[0].y_s;
                for s in &prof {
                    if s.t > t_peak {
                        t_peak = s.t;
                    }
                }
                let p_inf = prof.last().unwrap().p;
                let p_mid = 0.5 * (p_inf + p_stag);
                // Scan inward from freestream to locate the outermost half-pressure crossing
                for i in (0..prof.len() - 1).rev() {
                    if prof[i].p >= p_mid && prof[i + 1].p < p_mid {
                        let frac = (p_mid - prof[i + 1].p) / (prof[i].p - prof[i + 1].p).max(1e-30);
                        d_p50 = prof[i + 1].s_over_r + frac * (prof[i].s_over_r - prof[i + 1].s_over_r);
                        break;
                    }
                }
                // Locate peak |drho/ds| with 3-point parabolic sub-cell interpolation
                let mut best_i = 1usize;
                let mut best_g = -1.0_f64;
                for i in 1..prof.len() - 1 {
                    let ds = (prof[i + 1].s_over_r - prof[i - 1].s_over_r).max(1e-30);
                    let g = (prof[i - 1].rho - prof[i + 1].rho) / ds;
                    if g > best_g {
                        best_g = g;
                        best_i = i;
                    }
                }
                d_grad = prof[best_i].s_over_r;
                if best_i >= 2 && best_i + 2 < prof.len() {
                    let gm = (prof[best_i - 2].rho - prof[best_i].rho)
                        / (prof[best_i].s_over_r - prof[best_i - 2].s_over_r).max(1e-30);
                    let gp = (prof[best_i].rho - prof[best_i + 2].rho)
                        / (prof[best_i + 2].s_over_r - prof[best_i].s_over_r).max(1e-30);
                    let denom = gm - 2.0 * best_g + gp;
                    if denom.abs() > 1e-30 {
                        let delta_idx = (0.5 * (gm - gp) / denom).clamp(-0.5, 0.5);
                        let ds_loc = 0.5 * (prof[best_i + 1].s_over_r - prof[best_i - 1].s_over_r);
                        d_grad = prof[best_i].s_over_r + delta_idx * ds_loc;
                    }
                }
            }
        }

        d_p50 = comm.all_reduce_sum_f64(d_p50);
        d_grad = comm.all_reduce_sum_f64(d_grad);
        t_stag = comm.all_reduce_sum_f64(t_stag);
        tv_stag = comm.all_reduce_sum_f64(tv_stag);
        t_peak = comm.all_reduce_sum_f64(t_peak);
        p_stag = comm.all_reduce_sum_f64(p_stag);
        for s in 0..NUM_SPECIES {
            y_stag[s] = comm.all_reduce_sum_f64(y_stag[s]);
        }

        NoneqDiagnostics {
            step: self.step,
            sim_time: self.sim_time,
            dt: self.last_dt,
            l2_drho_rel,
            linf_drho_rel,
            delta_over_r_p50: d_p50,
            delta_over_r_grad_rho: d_grad,
            t_stag,
            tv_stag,
            t_peak,
            p_stag,
            y_stag,
            min_rho_s: g_min_rho_s,
            min_rho: g_min_rho,
            min_t: g_min_t,
            min_tv: g_min_tv,
            min_p: g_min_p,
            any_nonfinite: g_nonfinite,
            max_src_mass_drift: g_src_mass,
            max_src_elem_n_drift: g_src_n,
            max_src_elem_o_drift: g_src_o,
            max_src_energy_drift: g_src_e,
            bdry_mass_balance: net_mass.abs() / in_mass,
            bdry_elem_n_balance: net_n.abs() / in_n,
            bdry_elem_o_balance: net_o.abs() / in_o,
            bdry_energy_balance: net_e.abs() / in_e,
            global_rho_l2: g_rho_l2,
            fallback_count: g_fallbacks,
            fallback_failed: self.fallback.failed,
            fallback_unfinished: self.fallback.unfinished,
            fallback_mass_added: self.fallback.mass_added,
            last_bad_step: self.fallback.last_bad_step,
        }
    }
}

/// Convex combination `(1 - w) * a + w * b` of two numerical face fluxes.
#[inline]
fn blend_flux(a: &NoneqConsVar, b: &NoneqConsVar, w: f64) -> NoneqConsVar {
    let omw = 1.0 - w;
    let mut rho_s = [0.0; NUM_SPECIES];
    for s in 0..NUM_SPECIES {
        rho_s[s] = omw * a.rho_s[s] + w * b.rho_s[s];
    }
    NoneqConsVar {
        rho_s,
        rho_u: omw * a.rho_u + w * b.rho_u,
        rho_v: omw * a.rho_v + w * b.rho_v,
        rho_e_tot: omw * a.rho_e_tot + w * b.rho_e_tot,
        rho_ev: omw * a.rho_ev + w * b.rho_ev,
    }
}

/// Stack-allocated 6×6 Gaussian elimination with scaled partial pivoting (zero allocations).
#[inline]
fn solve_6x6(a_in: &[[f64; 6]; 6], b_in: &[f64; 6]) -> Option<[f64; 6]> {
    let mut a = *a_in;
    let mut b = *b_in;
    let mut scales = a.map(|row| row.into_iter().map(f64::abs).fold(0.0, f64::max));

    for col in 0..6 {
        let mut piv = col;
        let mut max_val = a[col][col].abs() / scales[col];
        for row in (col + 1)..6 {
            let v = a[row][col].abs() / scales[row];
            if v > max_val {
                max_val = v;
                piv = row;
            }
        }
        if a[piv][col].abs() < 1e-30 || !max_val.is_finite() {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
            scales.swap(col, piv);
        }
        let inv_diag = 1.0 / a[col][col];
        for row in (col + 1)..6 {
            let factor = a[row][col] * inv_diag;
            a[row][col] = 0.0;
            for k in (col + 1)..6 {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }

    let mut x = [0.0; 6];
    for row in (0..6).rev() {
        let mut sum = b[row];
        for k in (row + 1)..6 {
            sum -= a[row][k] * x[k];
        }
        let val = sum / a[row][row];
        if !val.is_finite() {
            return None;
        }
        x[row] = val;
    }
    Some(x)
}

// ─── Reusable GRASS Plugin ───────────────────────────────────────────────────

/// Latest step diagnostics resource populated by [`NoneqAxisymSpherePlugin`].
#[derive(Debug, Clone, Copy, Default)]
pub struct NoneqStepMetrics {
    pub dt: f64,
    pub l2_drho_rel: f64,
    pub linf_drho_rel: f64,
}

/// Reusable GRASS plugin wiring the 2-D axisymmetric 5-species 2-T solver into
/// `MeshScheduleSet::Update`.
pub struct NoneqAxisymSpherePlugin {
    pub config: NoneqAxisymConfig,
    pub rank: usize,
    pub n_ranks: usize,
}

impl NoneqAxisymSpherePlugin {
    pub fn new(config: NoneqAxisymConfig, rank: usize, n_ranks: usize) -> Self {
        Self {
            config,
            rank,
            n_ranks,
        }
    }
}

pub fn noneq_axisym_step_system(
    comm: Res<CommResource>,
    mut solver: ResMut<NoneqAxisymSolver>,
    mut metrics: ResMut<NoneqStepMetrics>,
) {
    let (dt, l2, linf) = solver.step_once(&comm);
    metrics.dt = dt;
    metrics.l2_drho_rel = l2;
    metrics.linf_drho_rel = linf;
}

impl Plugin for NoneqAxisymSpherePlugin {
    fn build(&self, app: &mut App) {
        let solver = NoneqAxisymSolver::new(self.config, self.rank, self.n_ranks);
        app.add_resource(solver);
        app.add_resource(NoneqStepMetrics::default());
        app.add_update_system(noneq_axisym_step_system, field_core::MeshScheduleSet::Update);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["noneq_axisym_sphere_solver"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

/// Helper: compute exact frozen Mach number of a freestream state.
pub fn freestream_mach(u_inf: f64, t_inf: f64, x_s: [f64; NUM_SPECIES]) -> f64 {
    let st = NoneqConsVar::from_rho_u_t_mole_fractions(1.0, u_inf, t_inf, x_s);
    let mut rho_r = 0.0;
    for s in 0..NUM_SPECIES {
        rho_r += st.rho_s[s] * SPECIES_R[s];
    }
    let gamma_f = 1.0 + rho_r / mixture_rho_cv_tr(&st.rho_s, t_inf);
    let a_inf = (gamma_f * rho_r * t_inf).sqrt();
    u_inf / a_inf
}

#[cfg(test)]
mod fallback_tests {
    use super::*;
    use grass_mpi::SingleProcessComm;

    fn solver() -> NoneqAxisymSolver {
        let config = NoneqAxisymConfig {
            mesh: SphereMeshConfig::new(0.007, 8, 8),
            thermo_kinetics: NoneqAir5Config::default(),
            flux: NoneqFluxKind::Rusanov,
            limiter: NoneqLimiter::Minmod,
            cfl: 0.4,
            enable_sources: true,
            freestream: NoneqConsVar::from_rho_u_t_mole_fractions(
                1.0, 0.0, 300.0, [0.79, 0.21, 0.0, 0.0, 0.0],
            ),
            t_inf: 300.0,
        };
        NoneqAxisymSolver::new(config, 0, 1)
    }

    #[test]
    fn fallback_mass_includes_clipping_and_integration() {
        let mut solver = solver();
        let old = solver.cfg.freestream;
        let mut input = old;
        input.rho_s[2] = -0.125;
        let out = solver.point_implicit_cell_update(0, old, input, 1e-9, 300.0, 300.0);
        assert_eq!(solver.total_fallbacks, 1);
        let expected = (out.rho() - input.rho()) * solver.mesh.vol[0];
        assert!(expected > 0.0);
        let comm = CommResource(Box::new(SingleProcessComm::new()));
        solver.fallback.finish_step(&comm, 1);
        let diag = solver.diagnostics(&comm, 0.0, 0.0);
        assert!((diag.fallback_mass_added - expected).abs() <= 1e-12 * expected.abs());
        assert_eq!(diag.fallback_failed, 0);
        assert_eq!(diag.fallback_unfinished, 0);
        assert_eq!(diag.last_bad_step, 0);
    }

    #[test]
    fn failed_fallback_is_counted() {
        let mut solver = solver();
        let old = solver.cfg.freestream;
        let mut input = old;
        input.rho_s[2] = f64::NAN;
        let out = solver.point_implicit_cell_update(0, old, input, 1e-9, 300.0, 300.0);
        assert!(out.rho_s[2].is_nan());
        assert_eq!(solver.total_fallbacks, 1);
        let comm = CommResource(Box::new(SingleProcessComm::new()));
        solver.fallback.finish_step(&comm, 1);
        let diag = solver.diagnostics(&comm, 0.0, 0.0);
        assert_eq!(diag.fallback_failed, 1);
        assert_eq!(diag.fallback_unfinished, 0);
        assert_eq!(diag.last_bad_step, 1);
    }
}
