//! Allocation-free Structure-of-Arrays (SoA) viscous operator assembly.
//!
//! Replaces the per-substep `Vec<ViscousCellState>` (AoS) and
//! `Vec<Vec<f64>>` coordinate allocations in [`crate::viscous_system`] with a
//! reusable [`ViscousScratch`] resource of flat `f64` / `u8` columns, evaluated
//! via [`field_efvm_eos::TransportModel::eval_soa`] with zero dynamic dispatch.
//!
//! The floating-point arithmetic matches [`crate::assemble_viscous_pr_thermal`]
//! bit-for-bit on all physical states (`rho > 0`, `T >= t_floor`), while
//! keeping all hot-loop buffers in flat SoA layout for CPU vectorization and
//! future GPU / CubeCL portability.

use std::borrow::Borrow;

use field_efvm_eos::{Eos, IdealGas, TransportModel};
use field_efvm_state::{CfdState, ConsVar, SolidMask, SolidWallThermal, WallFaceTemperatures};
use field_core::StructuredMesh;

use crate::{
    apply_wall_temperature, viscous_face_flux, viscous_neighbour_thermal_at_stretched, SeamGradients,
    ViscousCellState,
};

/// Reusable Structure-of-Arrays (SoA) scratch buffer for [`assemble_viscous_soa`].
///
/// Registered as a GRASS resource by [`crate::SolverPlugin`] when
/// `SolverConfig::viscous` is `true`. After the first substep warms up the
/// column capacities to `mesh.n_cells_total()`, subsequent substeps perform
/// **zero heap allocations**.
#[derive(Default, Debug)]
pub struct ViscousScratch {
    /// Velocity x-component `u` [m/s] per cell.
    pub vel_u: Vec<f64>,
    /// Velocity y-component `v` [m/s] per cell.
    pub vel_v: Vec<f64>,
    /// Velocity z-component `w` [m/s] per cell.
    pub vel_w: Vec<f64>,
    /// Static temperature `T` (K) per cell.
    pub temp: Vec<f64>,
    /// Dynamic viscosity `mu(T)` [Pa·s] per cell.
    pub mu: Vec<f64>,
    /// Per-cell specific heat `cp(T)` [J/(kg·K)] (used by the thermally-perfect EOS path).
    pub cp: Vec<f64>,
    /// Thermal conductivity `k(T) = mu(T) * cp / Pr` [W/(m·K)] per cell.
    pub kappa: Vec<f64>,
    /// Cell-centred velocity gradient columns `grad[m * 3 + axis][cell] = d(u_m)/d(x_axis)`.
    pub grad: [Vec<f64>; 9],
    /// Whether `grad` is populated for cell `c` (`1` = true, `0` = false).
    pub has_grad: Vec<u8>,
    /// Cached per-axis cell-centre coordinates (ghost layers included).
    pub coord: [Vec<f64>; 3],
    /// Neighbour gradients for seam ghosts, filled by [`crate::seam_gradient_system`].
    pub seam: SeamGradients,
    /// Concrete EOS for the ideal-gas fast path when available.
    pub(super) ideal_gas: Option<IdealGas>,
    cached_dims: [usize; 3],
    cached_ng: usize,
    cached_first: [f64; 3],
    cached_last: [f64; 3],
}

impl ViscousScratch {
    /// Ensure every per-cell SoA column has length `n`, allocating only on
    /// capacity growth.
    fn ensure_len(&mut self, n: usize) {
        if self.vel_u.len() != n {
            self.vel_u.resize(n, 0.0);
            self.vel_v.resize(n, 0.0);
            self.vel_w.resize(n, 0.0);
            self.temp.resize(n, 0.0);
            self.mu.resize(n, 0.0);
            self.cp.resize(n, 0.0);
            self.kappa.resize(n, 0.0);
            for col in &mut self.grad {
                col.resize(n, 0.0);
            }
            self.has_grad.resize(n, 0);
        }
    }

    /// Populate or reuse the cached per-axis cell-centre coordinates.
    fn refresh_coords<M: StructuredMesh>(&mut self, mesh: &M) {
        let total = mesh.total_dims();
        let ng = mesh.n_ghost();
        let mut first = [0.0f64; 3];
        let mut last = [0.0f64; 3];
        for axis in 0..3 {
            let mut raw0 = [ng, ng, ng];
            raw0[axis] = 0;
            first[axis] = mesh.cell_centroid(mesh.idx_raw(raw0[0], raw0[1], raw0[2]))[axis];
            let mut raw1 = [ng, ng, ng];
            raw1[axis] = total[axis].saturating_sub(1);
            last[axis] = mesh.cell_centroid(mesh.idx_raw(raw1[0], raw1[1], raw1[2]))[axis];
        }
        if self.cached_dims == total
            && self.cached_ng == ng
            && self.cached_first == first
            && self.cached_last == last
            && self.coord[0].len() == total[0]
            && self.coord[1].len() == total[1]
            && self.coord[2].len() == total[2]
        {
            return;
        }
        for axis in 0..3 {
            self.coord[axis].resize(total[axis], 0.0);
            for r in 0..total[axis] {
                let mut raw = [ng, ng, ng];
                raw[axis] = r;
                self.coord[axis][r] =
                    mesh.cell_centroid(mesh.idx_raw(raw[0], raw[1], raw[2]))[axis];
            }
        }
        self.cached_dims = total;
        self.cached_ng = ng;
        self.cached_first = first;
        self.cached_last = last;
    }

    /// Reconstruct one cell's [`ViscousCellState`] from the SoA columns.
    #[inline]
    pub fn cell_state(&self, c: usize) -> ViscousCellState {
        let has_grad = self.has_grad[c] != 0;
        let grad = if has_grad {
            [
                [self.grad[0][c], self.grad[1][c], self.grad[2][c]],
                [self.grad[3][c], self.grad[4][c], self.grad[5][c]],
                [self.grad[6][c], self.grad[7][c], self.grad[8][c]],
            ]
        } else {
            [[0.0; 3]; 3]
        };
        ViscousCellState {
            vel: [self.vel_u[c], self.vel_v[c], self.vel_w[c]],
            t: self.temp[c],
            mu: self.mu[c],
            kappa: self.kappa[c],
            grad,
            has_grad,
        }
    }

    /// Populate all SoA primitive, transport (`mu(T)`, `k(T)`), and centred
    /// velocity-gradient columns for `mesh` and `u` without dynamic dispatch
    /// and without heap allocation once warmed up.
    pub fn populate<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        gas: &IdealGas,
        transport: TransportModel,
    ) {
        use field_efvm_eos::Eos;

        let n = u.len();
        self.ensure_len(n);
        self.refresh_coords(mesh);

        // 1. Conserved -> primitive velocity + temperature (concrete IdealGas, no dyn).
        for (c, uc) in u.iter().enumerate() {
            if uc.rho > 0.0 {
                let p = gas.cons_to_prim(uc);
                self.vel_u[c] = p.u;
                self.vel_v[c] = p.v;
                self.vel_w[c] = p.w;
                self.temp[c] = p.t;
            } else {
                self.vel_u[c] = 0.0;
                self.vel_v[c] = 0.0;
                self.vel_w[c] = 0.0;
                self.temp[c] = 0.0;
            }
        }

        // 2. Batch SoA transport evaluation: mu(T) and k(T) = mu(T) * cp / Pr.
        transport.eval_soa(&self.temp, gas.cp_const(), &mut self.mu, &mut self.kappa);

        // 3. Centred velocity gradients for owned fluid cells.
        self.fill_gradients(mesh, mask);
    }

    /// Populate SoA columns using an arbitrary [`Eos`] (including thermally
    /// perfect gases with temperature-dependent `cp(T)`).
    pub fn populate_eos<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        eos: &dyn Eos,
        transport: TransportModel,
    ) {
        let n = u.len();
        self.ensure_len(n);
        self.refresh_coords(mesh);

        for (c, uc) in u.iter().enumerate() {
            if uc.rho > 0.0 {
                let p = eos.cons_to_prim(uc);
                self.vel_u[c] = p.u;
                self.vel_v[c] = p.v;
                self.vel_w[c] = p.w;
                self.temp[c] = p.t;
                self.cp[c] = eos.cp_state(uc);
            } else {
                self.vel_u[c] = 0.0;
                self.vel_v[c] = 0.0;
                self.vel_w[c] = 0.0;
                self.temp[c] = 0.0;
                self.cp[c] = 0.0;
            }
        }

        transport.eval_soa_cp(&self.temp, &self.cp, &mut self.mu, &mut self.kappa);
        self.fill_gradients(mesh, mask);
    }

    fn fill_gradients<M: StructuredMesh>(&mut self, mesh: &M, mask: Option<&SolidMask>) {
        self.has_grad.fill(0);
        let [ni, nj, nk] = mesh.dims();
        let ng = mesh.n_ghost();
        let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);

        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let raw = [i + ng, j + ng, k + ng];
                    let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                    if is_solid(c) {
                        continue;
                    }
                    for axis in 0..3 {
                        let mut lo_raw = raw;
                        let mut hi_raw = raw;
                        lo_raw[axis] -= 1;
                        hi_raw[axis] += 1;
                        let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                        let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                        let span = self.coord[axis][raw[axis] + 1] - self.coord[axis][raw[axis] - 1];
                        let s_lo = is_solid(c_lo);
                        let s_hi = is_solid(c_hi);

                        let u_lo = if s_lo { 0.0 } else { self.vel_u[c_lo] };
                        let u_hi = if s_hi { 0.0 } else { self.vel_u[c_hi] };
                        self.grad[axis][c] = (u_hi - u_lo) / span;

                        let v_lo = if s_lo { 0.0 } else { self.vel_v[c_lo] };
                        let v_hi = if s_hi { 0.0 } else { self.vel_v[c_hi] };
                        self.grad[3 + axis][c] = (v_hi - v_lo) / span;

                        let w_lo = if s_lo { 0.0 } else { self.vel_w[c_lo] };
                        let w_hi = if s_hi { 0.0 } else { self.vel_w[c_hi] };
                        self.grad[6 + axis][c] = (w_hi - w_lo) / span;
                    }
                    self.has_grad[c] = 1;
                }
            }
        }

        let mut seam = std::mem::take(&mut self.seam);
        seam.drain(mesh.halo_plan(), |c, grad| {
            for (col, g) in self.grad.iter_mut().zip(grad.as_flattened()) {
                col[c] = *g;
            }
            self.has_grad[c] = 1;
        });
        self.seam = seam;
    }
}

/// Allocation-free SoA viscous RHS assembly using a reusable [`ViscousScratch`].
///
/// Produces bit-identical RHS contributions to [`crate::assemble_viscous_pr_thermal`]
/// while evaluating `mu(T)` and `k(T) = mu(T) * cp / Pr` through
/// [`TransportModel::eval_soa`] with zero dynamic dispatch and zero per-step
/// heap allocation once `scratch` is warmed up.
pub fn assemble_viscous_soa<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    gas: &IdealGas,
    transport: TransportModel,
    solid_thermal: impl Borrow<SolidWallThermal>,
    scratch: &mut ViscousScratch,
) {
    assemble_viscous_soa_with_walls(
        mesh, state, mask, gas, transport, solid_thermal.borrow(), scratch, None,
    );
}

#[allow(clippy::too_many_arguments)]
pub(super) fn assemble_viscous_soa_with_walls<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    gas: &IdealGas,
    transport: TransportModel,
    solid_thermal: &SolidWallThermal,
    scratch: &mut ViscousScratch,
    walls: Option<&WallFaceTemperatures>,
) {
    scratch.populate(mesh, &state.u, mask, gas, transport);
    accumulate_viscous_from_scratch(
        mesh,
        state,
        mask,
        solid_thermal,
        transport,
        |t| gas.cp(t),
        scratch,
        walls,
    );
}

/// Allocation-free SoA viscous RHS assembly for an arbitrary [`Eos`] (including
/// thermally perfect gases with temperature-dependent `cp(T)`).
pub fn assemble_viscous_soa_eos<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &dyn Eos,
    transport: TransportModel,
    solid_thermal: impl Borrow<SolidWallThermal>,
    scratch: &mut ViscousScratch,
) {
    assemble_viscous_soa_eos_with_walls(
        mesh, state, mask, eos, transport, solid_thermal.borrow(), scratch, None,
    );
}

#[allow(clippy::too_many_arguments)]
pub(super) fn assemble_viscous_soa_eos_with_walls<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &dyn Eos,
    transport: TransportModel,
    solid_thermal: &SolidWallThermal,
    scratch: &mut ViscousScratch,
    walls: Option<&WallFaceTemperatures>,
) {
    scratch.populate_eos(mesh, &state.u, mask, eos, transport);
    accumulate_viscous_from_scratch(
        mesh,
        state,
        mask,
        solid_thermal,
        transport,
        |t| eos.cp(t),
        scratch,
        walls,
    );
}

#[allow(clippy::too_many_arguments)]
fn accumulate_viscous_from_scratch<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    solid_thermal: &SolidWallThermal,
    transport: TransportModel,
    eval_cp: impl Fn(f64) -> f64,
    scratch: &ViscousScratch,
    walls: Option<&WallFaceTemperatures>,
) {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    let uniform_wall_transport = match solid_thermal {
        SolidWallThermal::Isothermal(t_wall) => Some(transport.eval(*t_wall, eval_cp(*t_wall))),
        SolidWallThermal::Adiabatic
        | SolidWallThermal::MovingAdiabatic
        | SolidWallThermal::RadiativeEquilibrium { .. }
        | SolidWallThermal::Field(_) => None,
    };
    let eval_wall_transport = |c_solid: usize| -> Option<(f64, f64)> {
        if let Some(pair) = uniform_wall_transport {
            return Some(pair);
        }
        if let SolidWallThermal::Field(_) = solid_thermal {
            let t_wall = solid_thermal.wall_temperature(c_solid).unwrap();
            return Some(transport.eval(t_wall, eval_cp(t_wall)));
        }
        None
    };

    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let interior = [i, j, k];
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                let sc = scratch.cell_state(c);
                let mut d = ConsVar::ZERO;

                for axis in 0..3 {
                    let mut lo_raw = raw;
                    let mut hi_raw = raw;
                    lo_raw[axis] -= 1;
                    hi_raw[axis] += 1;
                    let c_lo = mesh.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
                    let c_hi = mesh.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
                    let raw_lo = scratch.cell_state(c_lo);
                    let raw_hi = scratch.cell_state(c_hi);
                    let lo_solid = is_solid(c_lo);
                    let hi_solid = is_solid(c_hi);
                    let r = raw[axis];
                    let h_lo = scratch.coord[axis][r] - scratch.coord[axis][r - 1];
                    let h_hi = scratch.coord[axis][r + 1] - scratch.coord[axis][r];
                    let w_axis = mesh.spacing(axis, interior[axis]);
                    let mut s_lo = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &raw_lo,
                        lo_solid,
                        c_lo,
                        solid_thermal,
                        h_lo,
                        w_axis,
                    );
                    let mut s_hi = viscous_neighbour_thermal_at_stretched(
                        &sc,
                        &raw_hi,
                        hi_solid,
                        c_hi,
                        solid_thermal,
                        h_hi,
                        w_axis,
                    );
                    if lo_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_lo) {
                            s_lo.mu = mu_w;
                            s_lo.kappa = kappa_w;
                        }
                    } else if interior[axis] == 0 {
                        if let Some(tw) = walls.and_then(|w| w.get(c, c_lo, &state.u[c_lo])) {
                            let pair = transport.eval(tw, eval_cp(tw));
                            apply_wall_temperature(&mut s_lo, sc.t, tw, h_lo, w_axis, pair);
                        }
                    }
                    if hi_solid {
                        if let Some((mu_w, kappa_w)) = eval_wall_transport(c_hi) {
                            s_hi.mu = mu_w;
                            s_hi.kappa = kappa_w;
                        }
                    } else if interior[axis] + 1 == [ni, nj, nk][axis] {
                        if let Some(tw) = walls.and_then(|w| w.get(c, c_hi, &state.u[c_hi])) {
                            let pair = transport.eval(tw, eval_cp(tw));
                            apply_wall_temperature(&mut s_hi, sc.t, tw, h_hi, w_axis, pair);
                        }
                    }

                    let f_lo = viscous_face_flux(axis, &s_lo, &sc, h_lo);
                    let f_hi = viscous_face_flux(axis, &sc, &s_hi, h_hi);

                    let inv_w = 1.0 / w_axis;
                    d.rho_u += (f_hi.stress[0] - f_lo.stress[0]) * inv_w;
                    d.rho_v += (f_hi.stress[1] - f_lo.stress[1]) * inv_w;
                    d.rho_w += (f_hi.stress[2] - f_lo.stress[2]) * inv_w;
                    d.rho_e += (f_hi.energy - f_lo.energy) * inv_w;
                }

                state.rhs[c] += d;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assemble_viscous_pr_thermal;
    use field_efvm_eos::{Eos, IdealGas, Prandtl, SutherlandParams, TransportModel, Viscosity};
    use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
    use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};

    fn make_mesh(nx: usize, ny: usize, nz: usize, stretched_y: bool) -> UniformMesh {
        let y_edges = if stretched_y {
            Some(
                (0..=ny)
                    .map(|j| {
                        let s = j as f64 / ny as f64;
                        // Smoothly stretched in [0, 1]
                        s * s * 0.5 + s * 0.5
                    })
                    .collect(),
            )
        } else {
            None
        };
        UniformMesh::from_config(&UniformMeshConfig {
            nx,
            ny,
            nz,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges,
            z_edges: None,
        })
    }

    fn make_smooth_state(mesh: &UniformMesh, gas: &IdealGas) -> CfdState {
        let n = mesh.n_cells_total();
        let mut u = vec![ConsVar::ZERO; n];
        for (c, slot) in u.iter_mut().enumerate() {
            let x = mesh.cell_centroid(c);
            let t = 300.0 + 900.0 * x[1].clamp(0.0, 1.0) + 80.0 * (2.0 * x[0]).sin();
            let p = 1000.0;
            let rho = p / (gas.r_gas * t);
            let ux = 200.0 * x[1] + 15.0 * (3.0 * x[0]).cos();
            let uy = 10.0 * (2.0 * x[1]).sin();
            let uz = 5.0 * x[2];
            *slot = gas.prim_to_cons(&PrimVar::new(rho, ux, uy, uz, p, t));
        }
        CfdState {
            u,
            rhs: vec![ConsVar::ZERO; n],
            u0: vec![ConsVar::ZERO; n],
        }
    }

    fn assert_cons_bitwise_eq(a: ConsVar, b: ConsVar, label: &str) {
        assert_eq!(a.rho.to_bits(), b.rho.to_bits(), "{label}: rho mismatch ({} vs {})", a.rho, b.rho);
        assert_eq!(a.rho_u.to_bits(), b.rho_u.to_bits(), "{label}: rho_u mismatch ({} vs {})", a.rho_u, b.rho_u);
        assert_eq!(a.rho_v.to_bits(), b.rho_v.to_bits(), "{label}: rho_v mismatch ({} vs {})", a.rho_v, b.rho_v);
        assert_eq!(a.rho_w.to_bits(), b.rho_w.to_bits(), "{label}: rho_w mismatch ({} vs {})", a.rho_w, b.rho_w);
        assert_eq!(a.rho_e.to_bits(), b.rho_e.to_bits(), "{label}: rho_e mismatch ({} vs {})", a.rho_e, b.rho_e);
    }

    #[test]
    fn soa_matches_aos_bitwise_constant_and_sutherland_uniform_and_stretched() {
        let gas = IdealGas::air();
        let pr = Prandtl(0.71);

        for stretched_y in [false, true] {
            let mesh = make_mesh(5, 8, 4, stretched_y);
            let mut scratch = ViscousScratch::default();

            for visc in [Viscosity::Constant(0.025), Viscosity::Sutherland] {
                let model = TransportModel::from_resources(visc, pr);
                let mut state_aos = make_smooth_state(&mesh, &gas);
                let mut state_soa = make_smooth_state(&mesh, &gas);

                assemble_viscous_pr_thermal(
                    &mesh,
                    &mut state_aos,
                    None,
                    &gas,
                    &visc,
                    pr,
                    SolidWallThermal::Adiabatic,
                );
                assemble_viscous_soa(
                    &mesh,
                    &mut state_soa,
                    None,
                    &gas,
                    model,
                    SolidWallThermal::Adiabatic,
                    &mut scratch,
                );

                let [ni, nj, nk] = mesh.dims();
                for k in 0..nk {
                    for j in 0..nj {
                        for i in 0..ni {
                            let c = mesh.idx(i, j, k);
                            assert_cons_bitwise_eq(
                                state_soa.rhs[c],
                                state_aos.rhs[c],
                                &format!("stretched={stretched_y} visc={visc:?} cell=({i},{j},{k})"),
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn soa_matches_aos_bitwise_with_ibm_mask_adiabatic_and_isothermal() {
        let gas = IdealGas::air();
        let pr = Prandtl::AIR;
        let mesh = make_mesh(4, 6, 3, false);
        let n = mesh.n_cells_total();
        let mut mask = SolidMask { solid: vec![false; n] };
        let [ni, _nj, nk] = mesh.dims();
        for k in 0..nk {
            for i in 0..ni {
                mask.solid[mesh.idx(i, 0, k)] = true;
            }
        }

        let mut scratch = ViscousScratch::default();
        let varied_field = SolidWallThermal::Field(
            (0..n).map(|c| 280.0 + 40.0 * (c % 7) as f64 / 6.0).collect(),
        );
        for solid_thermal in [
            SolidWallThermal::Adiabatic,
            SolidWallThermal::Isothermal(300.0),
            SolidWallThermal::RadiativeEquilibrium {
                emissivity: 0.85,
                t_ambient: 0.0,
            },
            SolidWallThermal::uniform_field(n, 300.0),
            varied_field,
        ] {
            let mut state_aos = make_smooth_state(&mesh, &gas);
            let mut state_soa = make_smooth_state(&mesh, &gas);

            assemble_viscous_pr_thermal(
                &mesh,
                &mut state_aos,
                Some(&mask),
                &gas,
                &Viscosity::Sutherland,
                pr,
                &solid_thermal,
            );
            assemble_viscous_soa(
                &mesh,
                &mut state_soa,
                Some(&mask),
                &gas,
                TransportModel::sutherland_air(),
                &solid_thermal,
                &mut scratch,
            );

            for c in 0..n {
                assert_cons_bitwise_eq(
                    state_soa.rhs[c],
                    state_aos.rhs[c],
                    &format!("ibm {solid_thermal:?} c={c}"),
                );
            }
        }
    }

    #[test]
    fn soa_zero_reallocations_after_warmup() {
        let gas = IdealGas::air();
        let mesh = make_mesh(4, 6, 3, true);
        let mut state = make_smooth_state(&mesh, &gas);
        let mut scratch = ViscousScratch::default();
        let model = TransportModel::sutherland_air_white();

        // Warmup call sizes all SoA columns and caches axis coordinates.
        assemble_viscous_soa(
            &mesh,
            &mut state,
            None,
            &gas,
            model,
            SolidWallThermal::Adiabatic,
            &mut scratch,
        );

        let ptrs_before = (
            scratch.vel_u.as_ptr(),
            scratch.vel_v.as_ptr(),
            scratch.vel_w.as_ptr(),
            scratch.temp.as_ptr(),
            scratch.mu.as_ptr(),
            scratch.kappa.as_ptr(),
            scratch.has_grad.as_ptr(),
            scratch.coord[0].as_ptr(),
            scratch.coord[1].as_ptr(),
            scratch.coord[2].as_ptr(),
        );
        let grad_ptrs_before: Vec<*const f64> = scratch.grad.iter().map(|v| v.as_ptr()).collect();

        // Repeat 5 times with modified state: zero reallocations must occur.
        for step in 0..5 {
            for r in &mut state.rhs {
                *r = ConsVar::ZERO;
            }
            state.u[mesh.idx(1, 2, 1)].rho_e += 1.0 + step as f64;
            assemble_viscous_soa(
                &mesh,
                &mut state,
                None,
                &gas,
                model,
                SolidWallThermal::Adiabatic,
                &mut scratch,
            );
        }

        let ptrs_after = (
            scratch.vel_u.as_ptr(),
            scratch.vel_v.as_ptr(),
            scratch.vel_w.as_ptr(),
            scratch.temp.as_ptr(),
            scratch.mu.as_ptr(),
            scratch.kappa.as_ptr(),
            scratch.has_grad.as_ptr(),
            scratch.coord[0].as_ptr(),
            scratch.coord[1].as_ptr(),
            scratch.coord[2].as_ptr(),
        );
        let grad_ptrs_after: Vec<*const f64> = scratch.grad.iter().map(|v| v.as_ptr()).collect();
        assert_eq!(ptrs_before, ptrs_after, "ViscousScratch reallocated primary SoA buffers");
        assert_eq!(grad_ptrs_before, grad_ptrs_after, "ViscousScratch reallocated gradient buffers");
    }

    #[test]
    fn sutherland_linear_temperature_produces_exact_dk_dt_curvature() {
        // For u = 0 and linear T(y) = T0 + slope * y:
        //   - Constant k: d/dy(k dT/dy) = 0 identically.
        //   - Sutherland k(T): d/dy(k(T) dT/dy) = k'(T) * slope^2 > 0.
        let gas = IdealGas::air();
        let params = SutherlandParams::AIR_WHITE;
        let pr = Prandtl(0.71);
        let model_suth = TransportModel::sutherland(params, pr);
        let model_const = TransportModel::constant(params.mu(300.0), pr);

        let ny = 64;
        let mesh = make_mesh(3, ny, 1, false);
        let t0 = 300.0;
        let slope = 900.0; // T in [300, 1200] K across y in [0, 1]
        let p0 = 1000.0;

        let build = || {
            let n = mesh.n_cells_total();
            let mut u = vec![ConsVar::ZERO; n];
            for (c, slot) in u.iter_mut().enumerate() {
                let y = mesh.cell_centroid(c)[1];
                let t = (t0 + slope * y).max(50.0);
                let rho = p0 / (gas.r_gas * t);
                *slot = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
            }
            CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] }
        };

        let mut scratch = ViscousScratch::default();
        let mut st_const = build();
        assemble_viscous_soa(&mesh, &mut st_const, None, &gas, model_const, SolidWallThermal::Adiabatic, &mut scratch);
        let mut st_suth = build();
        assemble_viscous_soa(&mesh, &mut st_suth, None, &gas, model_suth, SolidWallThermal::Adiabatic, &mut scratch);

        let cp_over_pr = gas.cp_const() / pr.0;
        let mid_c = mesh.idx(1, ny / 2, 0);
        let y_mid = mesh.cell_centroid(mid_c)[1];
        let t_mid = t0 + slope * y_mid;
        let exact_rhs_e = params.dmu_dt(t_mid) * cp_over_pr * slope * slope;

        assert!(
            st_const.rhs[mid_c].rho_e.abs() < 1e-10,
            "constant-k linear T should have zero energy RHS, got {}",
            st_const.rhs[mid_c].rho_e
        );
        let rel_err = (st_suth.rhs[mid_c].rho_e - exact_rhs_e).abs() / exact_rhs_e.abs();
        assert!(
            rel_err < 1e-3,
            "Sutherland d/dy(k(T) dT/dy) mismatch: got {}, exact {}, rel={rel_err}",
            st_suth.rhs[mid_c].rho_e,
            exact_rhs_e
        );
    }
}
