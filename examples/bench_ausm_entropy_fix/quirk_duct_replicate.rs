//! **Quirk's odd–even decoupling test** — a Mach-6 planar shock propagating down
//! a duct whose grid centre-line is perturbed by a fraction of a cell.
//!
//! # This file is a REPLICATE — read this first
//!
//! `examples/bench_carbuncle/quirk_duct.rs` is owned by a concurrent goal and
//! must not be edited, so arm (3) of `bench_ausm_entropy_fix` carries its own
//! copy. This file is that copy, **byte-identical except** for one added
//! option, `--sound-speed mean | eq28 | eq30`, which is threaded into
//! `Scheme::flux` and into the printed/JSON record, plus a `--flux` default of
//! `ausm` instead of `hllc`. Nothing about the mesh, the perturbation, the
//! initial condition, the fixed `dt`, the diagnostic, the freeze rule or the
//! `1e-2` band was touched, and the band is **not** to be moved.
//!
//! The fidelity of the replicate is not asserted, it is *measured*: run with
//! `--sound-speed mean` it must reproduce `bench_ausm_plus_up`'s committed
//! `Dmax = 2.450994e-01` for `--flux ausm`. That number was produced by
//! `bench_carbuncle`'s own binary, so agreement to all printed digits is
//! simultaneously (a) evidence this replicate is faithful and (b) evidence that
//! adding `InterfaceSoundSpeed` to `field_efvm_riemann` left the default path exactly
//! where it was. `sweep.py` runs `bench_carbuncle_quirk --flux ausm` unmodified
//! as the third leg of that comparison.
//!
//! The duplication is deliberate and is reported as a promotion candidate (see
//! this bench's README §Reusable pieces): `PerturbedDuctMesh` + `RotatedFlux`
//! want to be a crate, at which point both copies collapse into one.
//!
//! # The test, from the primary source
//!
//! Quirk, *A contribution to the great Riemann solver debate*, ICASE Report
//! 92-64 / NASA CR-191409 (1992), published as Int. J. Numer. Methods Fluids
//! **18**(6):555–574 (1994), §2.6 "Odd-Even Decoupling". Quoting the report:
//!
//! > Figure 5 shows several snapshots of the density contours from the simulation
//! > of a plane shock wave, `Ms = 6` with `γ = 1.4`, propagating down a duct. For
//! > this calculation we have used Roe's scheme, together with a nominally uniform
//! > grid of 20 by 800 cells, with unit spacing, the centre-line of which is
//! > perturbed from that of a perfectly uniform mesh in the following manner
//! >
//! > ```text
//! > Y_{i,jmid} = Y_{jmid} + 10^-6   for i even,
//! > Y_{i,jmid} = Y_{jmid} - 10^-6   for i odd.
//! > ```
//! >
//! > This perturbation to the grid centre-line promotes odd-even decoupling along
//! > the length of the shock. Note that the shock has propagated some 15 channel
//! > widths before the decoupling first becomes apparent […] As the shock
//! > continues to propagate down the duct, so the decoupling becomes progressively
//! > worse until the shock breaks down completely. However, at no stage in the
//! > calculation does the code blow up in the sense that it generates a floating
//! > point exception; it simply goes astray.
//!
//! Everything in this example's set-up is taken from that paragraph: `Ms = 6`,
//! `γ = 1.4`, a 20 × 800 duct of unit-spacing cells, and the `±10⁻⁶` alternating
//! perturbation applied to the **centre-line node row only**. Quirk's §3 analysis
//! shows the mechanism: for Roe's and Godunov's schemes the sawtooth *pressure*
//! perturbation feeds the sawtooth *density* perturbation, whereas for Einfeldt's
//! HLLE scheme it does not — hence Quirk's cure (§4), an HLLE blend switched on
//! near strong shocks.
//!
//! # Why this needs its own mesh
//!
//! Quirk's perturbation is a function of the **streamwise** index `i` applied to
//! one transverse node row. `field_core::UniformMesh` supports per-axis
//! stretching (`spacing(axis, n)`), which is separable and therefore cannot
//! express it. This example therefore carries a benchmark-local
//! [`PerturbedDuctMesh`] that implements `FvMesh + CartesianMesh` exactly as
//! FIELD's trait documentation invites ("an unstructured mesh would implement
//! `FvMesh` alone"), so the case rides the **production** `field_efvm_solver` flux
//! assembly, boundary fill, CFL, MUSCL slope pass and SSP-RK3 integrator
//! unchanged. The only other benchmark-local piece is [`RotatedFlux`], a
//! normal-frame wrapper around any `RiemannFlux`: the trait's default
//! `flux_normal` handles axis-aligned normals only, and the perturbed centre-line
//! tilts the centre face row by `≈2ε/Δx` radians. The trait documentation asks
//! for exactly this ("A mesh with rotated/unstructured faces must override this
//! with a true normal-frame solver").
//!
//! The perturbed cells are *exact*: a cell whose top edge runs from `10+ε` to
//! `10−ε` over a unit `Δx` has mean height exactly `1`, so every control volume
//! is still exactly `Δx·Δy·Δz`. The perturbation enters only through the tilted
//! centre-row face normals and the `±ε` change in the length of the vertical
//! faces bounding the two centre cell rows — which is precisely the "systematic
//! perturbation" Quirk's mechanism needs.
//!
//! # Diagnostic and pass band
//!
//! Quirk's own diagnostic is the transverse (across-duct) sawtooth in the
//! pressure and density fields within the shock (his Figure 6, "a series of
//! slices across the duct, for both the density and pressure fields"). The
//! quantitative form used here is the **maximum transverse pressure deviation**,
//! normalised by the shock's own pressure jump:
//!
//! ```text
//! D(i)  = [ max_j p(i,j) − min_j p(i,j) ] / (p2 − p1)
//! Dmax  = max over diagnostic steps, max over columns i in the shock window
//! ```
//!
//! A planar shock on a planar grid has `D ≡ 0`. The seeded perturbation is
//! `ε/Δy = 10⁻⁶`, so a scheme that merely responds *linearly* to the geometry
//! keeps `D = O(10⁻⁶ … 10⁻⁵)`; odd-even decoupling drives it to `O(1)` ("the
//! shock breaks down completely"). The pass band is set at
//!
//! ```text
//! PASS  if  Dmax <= 1e-2   over 2000 completed steps
//! ```
//!
//! i.e. four orders of magnitude above the seeded perturbation and about two
//! below breakdown. The band is deliberately generous: the stable/unstable gap
//! here is many orders of magnitude, so nothing hinges on its exact placement,
//! and a scheme that fails will fail by orders of magnitude rather than
//! marginally. The raw `Dmax` is always printed so the margin is visible.
//!
//! Run:
//!
//! ```text
//! cargo run --release -p dev_field_efvm --example bench_carbuncle_quirk -- \
//!     --flux hllc --steps 2000 --csv out/quirk_hllc.csv
//! ```

#[path = "../_sweeplib/host_label.rs"]
mod host_label;

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_riemann::{AusmPlusUp, Hllc, HllcTextbook, InterfaceSoundSpeed, RiemannFlux, Rusanov};
use field_efvm_solver::{
    compute_slopes_system, flux_system, muscl_flux_system, record_unusable_states, CfdCorePlugin,
    IdealGasPlugin, IntegratorPlugin, MusclSlopes, RiemannFluxResource, SlopeLimiter, SolverConfig,
    SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, CartesianMesh, CommPlugin, Face, FieldRegistry, FieldRegistryPlugin, FvMesh,
    HaloPlan, MeshScheduleSet, Vec3,
};
use grass_app::prelude::*;
use std::sync::Arc;
use std::time::Instant;

const R_GAS: f64 = 287.058; // matches IdealGas::air()

// ─────────────────────────────────────────────────────────────────────────────
// Quirk's perturbed-centre-line duct mesh
// ─────────────────────────────────────────────────────────────────────────────

/// A 2-D duct of unit-spacing quadrilateral cells whose **centre-line node row**
/// is displaced by `±eps` in alternating streamwise columns, after Quirk (1992)
/// §2.6. Topologically Cartesian (so it implements `CartesianMesh` for the MUSCL
/// slope pass), geometrically curvilinear on that one row.
///
/// Storage mirrors `UniformMesh`: a padded raw array with `ng` ghost layers per
/// side, raw index `((ir * njt) + jr) * nkt + kr`.
pub struct PerturbedDuctMesh {
    ni: usize,
    nj: usize,
    nk: usize,
    ng: usize,
    nit: usize,
    njt: usize,
    nkt: usize,
    dx: f64,
    dy: f64,
    dz: f64,
    /// Interior **node** row that is perturbed (`nj/2` = the duct centre-line).
    jmid: i64,
    /// Perturbation amplitude in physical units (Quirk: `10⁻⁶` at unit spacing).
    eps: f64,
    /// Precomputed 6-neighbour table for `CartesianMesh::axis_neighbors`.
    axis_nbr: Vec<usize>,
    halo: HaloPlan,
}

impl PerturbedDuctMesh {
    /// `ni × nj` interior cells of size `dx × dy × dz`, `ng` ghost layers,
    /// centre-line perturbation amplitude `eps`. `nj` must be even so the duct
    /// has a genuine centre-line node row.
    pub fn new(ni: usize, nj: usize, ng: usize, dx: f64, dy: f64, dz: f64, eps: f64) -> Self {
        assert!(nj.is_multiple_of(2), "duct needs an even transverse cell count");
        assert!(ng >= 1, "need at least one ghost layer");
        let (nk, nit, njt, nkt) = (1, ni + 2 * ng, nj + 2 * ng, 1 + 2 * ng);
        let mut m = Self {
            ni,
            nj,
            nk,
            ng,
            nit,
            njt,
            nkt,
            dx,
            dy,
            dz,
            jmid: (nj / 2) as i64,
            eps,
            axis_nbr: Vec::new(),
            halo: HaloPlan::empty(),
        };
        // Neighbour table: one index per (cell, axis, side). Non-local cells get
        // their own index (never read — `axis_neighbors` returns `&[]` for them).
        let n = m.n_cells_total();
        m.axis_nbr = vec![0usize; 6 * n];
        for ir in 0..nit {
            for jr in 0..njt {
                for kr in 0..nkt {
                    let c = m.raw_idx(ir, jr, kr);
                    let step = [
                        (ir + 1 < nit).then(|| m.raw_idx(ir + 1, jr, kr)),
                        (ir > 0).then(|| m.raw_idx(ir - 1, jr, kr)),
                        (jr + 1 < njt).then(|| m.raw_idx(ir, jr + 1, kr)),
                        (jr > 0).then(|| m.raw_idx(ir, jr - 1, kr)),
                        (kr + 1 < nkt).then(|| m.raw_idx(ir, jr, kr + 1)),
                        (kr > 0).then(|| m.raw_idx(ir, jr, kr - 1)),
                    ];
                    for (d, s) in step.iter().enumerate() {
                        m.axis_nbr[c * 6 + d] = s.unwrap_or(c);
                    }
                }
            }
        }
        m
    }

    #[inline]
    fn raw_idx(&self, ir: usize, jr: usize, kr: usize) -> usize {
        (ir * self.njt + jr) * self.nkt + kr
    }

    /// Flat index of interior cell `(i, j, k)`.
    #[inline]
    pub fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        self.raw_idx(i + self.ng, j + self.ng, k + self.ng)
    }

    /// Interior cell counts.
    #[inline]
    pub fn dims(&self) -> [usize; 3] {
        [self.ni, self.nj, self.nk]
    }

    #[inline]
    fn decode(&self, c: usize) -> (i64, i64, i64) {
        let kr = c % self.nkt;
        let jr = (c / self.nkt) % self.njt;
        let ir = c / (self.nkt * self.njt);
        (
            ir as i64 - self.ng as i64,
            jr as i64 - self.ng as i64,
            kr as i64 - self.ng as i64,
        )
    }

    /// Quirk's node field: `y` of node `(i, j)`. Flat everywhere except the
    /// centre-line row `j == jmid`, which alternates `±eps` with the parity of
    /// the streamwise node index `i`. Defined for ghost-extended indices too, so
    /// ghost-cell geometry is continuous with the interior.
    #[inline]
    fn node_y(&self, i: i64, j: i64) -> f64 {
        let base = j as f64 * self.dy;
        if j == self.jmid {
            if i.rem_euclid(2) == 0 {
                base + self.eps
            } else {
                base - self.eps
            }
        } else {
            base
        }
    }

    /// The four `(x, y)` corners of cell `(i, j)`, counter-clockwise from the
    /// lower-left. The two vertical sides sit at `x = i·Δx` and `(i+1)·Δx`.
    #[inline]
    fn corners(&self, i: i64, j: i64) -> [[f64; 2]; 4] {
        let x0 = i as f64 * self.dx;
        let x1 = (i + 1) as f64 * self.dx;
        [
            [x0, self.node_y(i, j)],
            [x1, self.node_y(i + 1, j)],
            [x1, self.node_y(i + 1, j + 1)],
            [x0, self.node_y(i, j + 1)],
        ]
    }

    /// Signed area and centroid of a convex quad, by the exact polygon formulae.
    #[inline]
    fn quad_area_centroid(q: &[[f64; 2]; 4]) -> (f64, [f64; 2]) {
        let mut a2 = 0.0; // 2·area
        let mut cx = 0.0;
        let mut cy = 0.0;
        for n in 0..4 {
            let (p, r) = (q[n], q[(n + 1) % 4]);
            let cross = p[0] * r[1] - r[0] * p[1];
            a2 += cross;
            cx += (p[0] + r[0]) * cross;
            cy += (p[1] + r[1]) * cross;
        }
        let area = 0.5 * a2;
        (area, [cx / (3.0 * a2), cy / (3.0 * a2)])
    }

    /// `z` centre of cell layer `k`.
    #[inline]
    fn z_center(&self, k: i64) -> f64 {
        (k as f64 + 0.5) * self.dz
    }
}

impl FvMesh for PerturbedDuctMesh {
    fn n_local_cells(&self) -> usize {
        self.ni * self.nj * self.nk
    }

    fn n_cells_total(&self) -> usize {
        self.nit * self.njt * self.nkt
    }

    fn is_local_cell(&self, c: usize) -> bool {
        let (i, j, k) = self.decode(c);
        i >= 0
            && j >= 0
            && k >= 0
            && (i as usize) < self.ni
            && (j as usize) < self.nj
            && (k as usize) < self.nk
    }

    fn cell_volume(&self, c: usize) -> f64 {
        let (i, j, _) = self.decode(c);
        let (area, _) = Self::quad_area_centroid(&self.corners(i, j));
        area * self.dz
    }

    fn cell_centroid(&self, c: usize) -> Vec3 {
        let (i, j, k) = self.decode(c);
        let (_, ctr) = Self::quad_area_centroid(&self.corners(i, j));
        [ctr[0], ctr[1], self.z_center(k)]
    }

    fn for_each_face(&self, f: &mut dyn FnMut(&Face)) {
        let ng = self.ng as i64;
        for ii in 0..self.ni as i64 {
            for jj in 0..self.nj as i64 {
                for kk in 0..self.nk as i64 {
                    let owner = self.raw_idx(
                        (ii + ng) as usize,
                        (jj + ng) as usize,
                        (kk + ng) as usize,
                    );
                    let q = self.corners(ii, jj);
                    let (area_xy, ctr) = Self::quad_area_centroid(&q);
                    let zc = self.z_center(kk);

                    // +x: the vertical segment at x = (i+1)Δx.
                    {
                        let other = self.raw_idx(
                            (ii + ng + 1) as usize,
                            (jj + ng) as usize,
                            (kk + ng) as usize,
                        );
                        let len = q[2][1] - q[1][1];
                        let patch = (ii + 1 == self.ni as i64).then_some(BoundarySide::XHi as u32);
                        f(&Face {
                            owner,
                            other,
                            area_normal: [len * self.dz, 0.0, 0.0],
                            centroid: [q[1][0], 0.5 * (q[1][1] + q[2][1]), zc],
                            patch,
                        });
                    }
                    // -x: emitted only at the low edge (every other face is some
                    // cell's +x face).
                    if ii == 0 {
                        let other = self.raw_idx(
                            (ii + ng - 1) as usize,
                            (jj + ng) as usize,
                            (kk + ng) as usize,
                        );
                        let len = q[3][1] - q[0][1];
                        f(&Face {
                            owner,
                            other,
                            area_normal: [-len * self.dz, 0.0, 0.0],
                            centroid: [q[0][0], 0.5 * (q[0][1] + q[3][1]), zc],
                            patch: Some(BoundarySide::XLo as u32),
                        });
                    }
                    // +y: the (possibly tilted) segment from node (i,j+1) to
                    // (i+1,j+1). Outward normal · area = (−Δy_node, Δx, 0)·Δz,
                    // whose magnitude is exactly the segment length × Δz.
                    {
                        let other = self.raw_idx(
                            (ii + ng) as usize,
                            (jj + ng + 1) as usize,
                            (kk + ng) as usize,
                        );
                        let dyn_ = q[2][1] - q[3][1];
                        let patch = (jj + 1 == self.nj as i64).then_some(BoundarySide::YHi as u32);
                        f(&Face {
                            owner,
                            other,
                            area_normal: [-dyn_ * self.dz, self.dx * self.dz, 0.0],
                            centroid: [
                                0.5 * (q[3][0] + q[2][0]),
                                0.5 * (q[3][1] + q[2][1]),
                                zc,
                            ],
                            patch,
                        });
                    }
                    if jj == 0 {
                        let other = self.raw_idx(
                            (ii + ng) as usize,
                            (jj + ng - 1) as usize,
                            (kk + ng) as usize,
                        );
                        let dyn_ = q[1][1] - q[0][1];
                        f(&Face {
                            owner,
                            other,
                            area_normal: [dyn_ * self.dz, -self.dx * self.dz, 0.0],
                            centroid: [
                                0.5 * (q[0][0] + q[1][0]),
                                0.5 * (q[0][1] + q[1][1]),
                                zc,
                            ],
                            patch: Some(BoundarySide::YLo as u32),
                        });
                    }
                    // ±z: flat faces of area = the cell's xy area.
                    {
                        let other = self.raw_idx(
                            (ii + ng) as usize,
                            (jj + ng) as usize,
                            (kk + ng + 1) as usize,
                        );
                        f(&Face {
                            owner,
                            other,
                            area_normal: [0.0, 0.0, area_xy],
                            centroid: [ctr[0], ctr[1], zc + 0.5 * self.dz],
                            patch: Some(BoundarySide::ZHi as u32),
                        });
                    }
                    {
                        let other = self.raw_idx(
                            (ii + ng) as usize,
                            (jj + ng) as usize,
                            (kk + ng - 1) as usize,
                        );
                        f(&Face {
                            owner,
                            other,
                            area_normal: [0.0, 0.0, -area_xy],
                            centroid: [ctr[0], ctr[1], zc - 0.5 * self.dz],
                            patch: Some(BoundarySide::ZLo as u32),
                        });
                    }
                }
            }
        }
    }

    fn halo_plan(&self) -> &HaloPlan {
        &self.halo
    }
}

impl CartesianMesh for PerturbedDuctMesh {
    fn axis_neighbors(&self, c: usize, axis: usize, hi: bool) -> &[usize] {
        if !self.is_local_cell(c) {
            return &[];
        }
        let dir = axis * 2 + usize::from(!hi); // the table has the high side first
        &self.axis_nbr[c * 6 + dir..c * 6 + dir + 1]
    }
}

/// Installs a [`PerturbedDuctMesh`] as the app's mesh resource and sizes the
/// fields to it. Provides only `"mesh"` — this mesh is deliberately **not** a
/// `StructuredMesh` (its y-spacing is not separable), so the structured fast
/// path, viscous terms and structured CFL are unavailable by construction
/// rather than by accident.
struct PerturbedDuctMeshPlugin {
    ni: usize,
    nj: usize,
    ng: usize,
    eps: f64,
}

impl Plugin for PerturbedDuctMeshPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(PerturbedDuctMesh::new(
            self.ni, self.nj, self.ng, 1.0, 1.0, 1.0, self.eps,
        ));
        // Field sizing is `CfdCorePlugin`'s job (`resize_fields::<M>` in `Setup`),
        // so this plugin only installs the mesh resource.
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "comm"]
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Normal-frame (rotated) flux wrapper
// ─────────────────────────────────────────────────────────────────────────────

/// Wraps any [`RiemannFlux`] in a true normal-frame solve, so a face whose
/// normal is *not* axis-aligned is handled exactly instead of falling into the
/// trait's axis-aligned default. Momentum is rotated into the `(n̂, t̂₁, t̂₂)`
/// frame, the inner scheme solves the 1-D problem along `n̂` (its `dir = 0`
/// path), and the momentum flux is rotated back. Scalar fluxes (mass, energy)
/// are frame-invariant.
///
/// For an exactly axis-aligned normal this reduces to the inner scheme's own
/// direction-indexed `flux`, bit-for-bit, because the rotation becomes a signed
/// permutation of the momentum components.
struct RotatedFlux<F>(F);

/// Right-handed orthonormal frame with `n̂` as its first axis.
#[inline]
fn frame(n: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    // Pick the world axis least aligned with n̂ to seed t̂₁ (keeps it well
    // conditioned for every normal).
    let a = if n[0].abs() <= n[1].abs() && n[0].abs() <= n[2].abs() {
        [1.0, 0.0, 0.0]
    } else if n[1].abs() <= n[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    // t₁ = n × a, normalised; t₂ = n × t₁.
    let mut t1 = [
        n[1] * a[2] - n[2] * a[1],
        n[2] * a[0] - n[0] * a[2],
        n[0] * a[1] - n[1] * a[0],
    ];
    let m = (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]).sqrt();
    t1 = [t1[0] / m, t1[1] / m, t1[2] / m];
    let t2 = [
        n[1] * t1[2] - n[2] * t1[1],
        n[2] * t1[0] - n[0] * t1[2],
        n[0] * t1[1] - n[1] * t1[0],
    ];
    (n, t1, t2)
}

#[inline]
fn rotate_into(u: &ConsVar, e: &([f64; 3], [f64; 3], [f64; 3])) -> ConsVar {
    let m = [u.rho_u, u.rho_v, u.rho_w];
    let dot = |b: &[f64; 3]| m[0] * b[0] + m[1] * b[1] + m[2] * b[2];
    ConsVar::new(u.rho, dot(&e.0), dot(&e.1), dot(&e.2), u.rho_e)
}

#[inline]
fn rotate_out(f: &ConsVar, e: &([f64; 3], [f64; 3], [f64; 3])) -> ConsVar {
    let (a, b, c) = (f.rho_u, f.rho_v, f.rho_w);
    ConsVar::new(
        f.rho,
        a * e.0[0] + b * e.1[0] + c * e.2[0],
        a * e.0[1] + b * e.1[1] + c * e.2[1],
        a * e.0[2] + b * e.1[2] + c * e.2[2],
        f.rho_e,
    )
}

impl<F: RiemannFlux> RiemannFlux for RotatedFlux<F> {
    fn flux(&self, left: &ConsVar, right: &ConsVar, eos: &dyn Eos, dir: usize) -> ConsVar {
        self.0.flux(left, right, eos, dir)
    }

    fn flux_normal(
        &self,
        owner: &ConsVar,
        other: &ConsVar,
        eos: &dyn Eos,
        normal: [f64; 3],
    ) -> ConsVar {
        let e = frame(normal);
        let l = rotate_into(owner, &e);
        let r = rotate_into(other, &e);
        rotate_out(&self.0.flux(&l, &r, eos, 0), &e)
    }

    fn name(&self) -> &'static str {
        self.0.name()
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Diagnostic
// ─────────────────────────────────────────────────────────────────────────────

/// One diagnostic sample: Quirk's transverse sawtooth measures at one step.
struct Sample {
    step: u64,
    /// Mean shock-front position in cells.
    x_shock: f64,
    /// Front non-planarity: `max_j x_s(j) − min_j x_s(j)`, in cells.
    front_spread: f64,
    /// `max_i [max_j p − min_j p] / (p2 − p1)` over the shock window.
    dev_p: f64,
    /// Same for density, normalised by `ρ2 − ρ1`.
    dev_rho: f64,
}

/// Locate the shock front in each transverse row and measure the transverse
/// deviation of `p` and `ρ` over a window around it.
///
/// The front in row `j` is the largest interior column `i` whose pressure still
/// exceeds the half-jump level `½(p1+p2)` — i.e. the leading edge of the
/// captured shock. The window spans the full spread of the front plus a
/// `pad`-cell margin on each side, so it always contains the whole structure
/// Quirk sliced in his Figure 6.
#[allow(clippy::too_many_arguments)]
fn measure(
    mesh: &PerturbedDuctMesh,
    state: &CfdState,
    eos: &IdealGas,
    step: u64,
    p1: f64,
    p2: f64,
    rho1: f64,
    rho2: f64,
    pad: usize,
) -> Sample {
    let [ni, nj, _] = mesh.dims();
    let p_half = 0.5 * (p1 + p2);
    let mut front = vec![0usize; nj];
    for (j, front_j) in front.iter_mut().enumerate() {
        let mut last = 0usize;
        for i in 0..ni {
            if eos.pressure(&state.u[mesh.idx(i, j, 0)]) >= p_half {
                last = i;
            }
        }
        *front_j = last;
    }
    let fmin = *front.iter().min().unwrap();
    let fmax = *front.iter().max().unwrap();
    let lo = fmin.saturating_sub(pad);
    let hi = (fmax + pad).min(ni - 1);

    let mut dev_p = 0.0f64;
    let mut dev_rho = 0.0f64;
    for i in lo..=hi {
        let (mut pmin, mut pmax) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut rmin, mut rmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..nj {
            let u = &state.u[mesh.idx(i, j, 0)];
            let p = eos.pressure(u);
            pmin = pmin.min(p);
            pmax = pmax.max(p);
            rmin = rmin.min(u.rho);
            rmax = rmax.max(u.rho);
        }
        dev_p = dev_p.max((pmax - pmin) / (p2 - p1));
        dev_rho = dev_rho.max((rmax - rmin) / (rho2 - rho1));
    }

    Sample {
        step,
        x_shock: front.iter().map(|&f| f as f64).sum::<f64>() / nj as f64,
        front_spread: (fmax - fmin) as f64,
        dev_p,
        dev_rho,
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Case
// ─────────────────────────────────────────────────────────────────────────────

/// Which spatial scheme to gate.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Scheme {
    Rusanov,
    Hllc,
    HllcTextbook,
    MusclHllc,
    /// AUSM+-up (Liou, *JCP* 214:137-170, 2006) — see the cylinder driver.
    Ausm,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "rusanov" => Scheme::Rusanov,
            "hllc" => Scheme::Hllc,
            "hllc_textbook" => Scheme::HllcTextbook,
            "muscl_hllc" => Scheme::MusclHllc,
            "ausm" => Scheme::Ausm,
            _ => return None,
        })
    }
    fn label(self) -> &'static str {
        match self {
            Scheme::Rusanov => "rusanov",
            Scheme::Hllc => "hllc",
            Scheme::HllcTextbook => "hllc_textbook",
            Scheme::MusclHllc => "muscl_hllc",
            Scheme::Ausm => "ausm",
        }
    }
    fn flux(self, sound_speed: InterfaceSoundSpeed) -> Arc<dyn RiemannFlux> {
        match self {
            Scheme::Rusanov => Arc::new(RotatedFlux(Rusanov)),
            Scheme::Hllc | Scheme::MusclHllc => Arc::new(RotatedFlux(Hllc)),
            Scheme::HllcTextbook => Arc::new(RotatedFlux(HllcTextbook)),
            // The post-shock inflow is supersonic (M_2 = 1.725), and
            // `M_0^2 = min(1, max(Mbar^2, M_co^2))` clips at 1, so m_co = 1 is
            // Liou's "cut-off = free-stream Mach number" for this case.
            Scheme::Ausm => Arc::new(RotatedFlux(
                AusmPlusUp::with_cutoff_mach(1.0).with_sound_speed(sound_speed),
            )),
        }
    }
}

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| default.to_string())
}

fn main() {
    // ── Quirk §2.6 set-up ───────────────────────────────────────────────────
    let gamma = 1.4_f64;
    let ms = 6.0_f64; // "a plane shock wave, Ms = 6 with γ = 1.4"
    let ni: usize = arg("--nx", "800").parse().expect("--nx");
    let nj: usize = arg("--ny", "20").parse().expect("--ny"); // "20 by 800 cells"
    let eps: f64 = arg("--eps", "1e-6").parse().expect("--eps"); // "± 10^-6"
    let steps: u64 = arg("--steps", "2000").parse().expect("--steps");
    let diag_every: u64 = arg("--diag-every", "25").parse().expect("--diag-every");
    let x_shock0: f64 = arg("--shock-x", "5.0").parse().expect("--shock-x");
    let exit_margin: f64 = arg("--exit-margin", "20.0").parse().expect("--exit-margin");
    let band: f64 = arg("--band", "1e-2").parse().expect("--band");
    let cfl: f64 = arg("--cfl", "0.5").parse().expect("--cfl");
    let csv = arg("--csv", "");
    let json_path = arg("--json", "");
    // Hard per-case wall clock. A case that hits it stops where it is and
    // records `stop_reason = "wall_clock"`; it is never silently reported as a
    // PASS on a short run (see the verdict logic below). 0 disables the cap.
    let max_seconds: f64 = arg("--max-seconds", "1800").parse().expect("--max-seconds");
    let scheme = Scheme::parse(&arg("--flux", "ausm")).expect(
            "--flux must be one of: rusanov | hllc | hllc_textbook | muscl_hllc | ausm",
    );
    let sound_speed = InterfaceSoundSpeed::parse(&arg("--sound-speed", "mean"))
        .expect("--sound-speed must be one of: mean | eq28 | eq30");

    // Pre-shock gas at rest, scaled so a1 = 1 (⇒ shock speed W = Ms exactly, and
    // one step of unit CFL moves the shock one cell). γ = 1.4 ⇒ ρ1 = γ, p1 = 1
    // gives a1 = √(γ p1 / ρ1) = 1.
    let rho1 = gamma;
    let p1 = 1.0;
    let a1 = (gamma * p1 / rho1).sqrt();

    // Rankine–Hugoniot across a shock of Mach number Ms moving into still gas.
    let ms2 = ms * ms;
    let rho2 = rho1 * ((gamma + 1.0) * ms2) / ((gamma - 1.0) * ms2 + 2.0);
    let p2 = p1 * (2.0 * gamma * ms2 - (gamma - 1.0)) / (gamma + 1.0);
    let u2 = (2.0 / (gamma + 1.0)) * (ms - 1.0 / ms) * a1;
    let a2 = (gamma * p2 / rho2).sqrt();

    // Fixed Δt from the analytic post-shock state, using the standard
    // multi-dimensional sum form Δt·Σ_d (|v_d| + a)/Δ_d = CFL. Fixing it (rather
    // than recomputing per step) makes every scheme march on exactly the same
    // time grid, so the comparison isolates the flux function. Unit spacing ⇒
    // Δ_d = 1 for all d.
    let lambda = (u2.abs() + a2) + a2 + a2;
    let dt = cfl / lambda;

    let eos = IdealGas::air();
    let post = eos.prim_to_cons(&PrimVar::new(
        rho2,
        u2,
        0.0,
        0.0,
        p2,
        p2 / (rho2 * R_GAS),
    ));
    let pre = eos.prim_to_cons(&PrimVar::new(
        rho1,
        0.0,
        0.0,
        0.0,
        p1,
        p1 / (rho1 * R_GAS),
    ));
    let init = move |x: Vec3| if x[0] < x_shock0 { post } else { pre };

    println!("# Quirk odd-even decoupling duct (Quirk, ICASE 92-64 / IJNMF 18:555-574, 1994, sec 2.6)");
    println!("# flux = {}   mesh = {ni} x {nj} cells, unit spacing", scheme.label());
    println!("# a_1/2 = {} [{}]   (Liou 2006 sec 2.3 / Eq. 69; `mean` reproduces the committed arm)",
        sound_speed.label(), sound_speed.key());
    println!("# centre-line perturbation = +/- {eps:e} (Quirk: +/- 1e-6)");
    println!("# Ms = {ms}   gamma = {gamma}");
    println!("# pre-shock : rho = {rho1:.6}  p = {p1:.6}  u = 0        a = {a1:.6}");
    println!("# post-shock: rho = {rho2:.6}  p = {p2:.6}  u = {u2:.6}  a = {a2:.6}");
    println!("# fixed dt = {dt:.8} (CFL {cfl}, SSP-RK3)   shock starts at x = {x_shock0}");
    println!("# PASS BAND (fixed before running): max transverse pressure deviation");
    println!("#   D = max_i [max_j p - min_j p] / (p2 - p1) <= {band:e} over {steps} steps");
    println!("# diagnostic frozen once the front is within {exit_margin} cells of the outflow");
    println!("# hard per-case wall clock: {max_seconds} s (0 = none)");

    let cfg = SolverConfig {
        cfl,
        fixed_dt: Some(dt),
        viscous: false,
    };

    let bcs = BoundaryRegistry::default()
        // Behind the shock the flow is uniform and supersonic (M2 = u2/a2 > 1),
        // so the post-shock state is a characteristically correct hard inflow.
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: rho2, u: u2, v: 0.0, w: 0.0, p: p2 },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SlipWall) // the duct walls (flat, unperturbed)
        .with_axis(2, SlipWall); // 2-D span

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(PerturbedDuctMeshPlugin { ni, nj, ng: 2, eps })
        .add_plugins(IdealGasPlugin)
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(BoundaryPlugin::<PerturbedDuctMesh>::new(bcs));
    // Flux: the generic FvMesh sweep, or the MUSCL pair, wired by hand rather
    // than through `MusclPlugin` (whose capability contract asks for a
    // `StructuredMesh`, which this mesh deliberately is not).
    app.add_resource(RiemannFluxResource(scheme.flux(sound_speed)));
    if scheme == Scheme::MusclHllc {
        app.add_resource(MusclSlopes::default());
        app.add_resource(SlopeLimiter::Minmod);
        app.add_update_system(
            compute_slopes_system::<PerturbedDuctMesh>,
            MeshScheduleSet::PreFlux,
        );
        app.add_update_system(
            muscl_flux_system::<PerturbedDuctMesh>,
            MeshScheduleSet::Flux,
        );
    } else {
        app.add_update_system(flux_system::<PerturbedDuctMesh>, MeshScheduleSet::Flux);
    }
    app.add_plugins(CfdCorePlugin::<PerturbedDuctMesh>::new(cfg, init));
    // `CfdCorePlugin` claims `riemann_flux` is a requirement, satisfied above by
    // the hand-wired resource + system; declare it so the contract check passes.
    app.add_plugins(HandWiredFluxPlugin);
    app.prepare();
    record_unusable_states(&mut app); // The loop below looks for a lost flow itself.

    // ── March ───────────────────────────────────────────────────────────────
    let mut samples: Vec<Sample> = Vec::new();
    let mut dmax = 0.0f64;
    let mut dmax_at: (u64, f64) = (0, 0.0);
    let mut frozen = false;
    let mut nonphysical_at: Option<u64> = None;
    let t0 = Instant::now();
    let mut stop_reason = "steps_complete";
    let mut steps_done = 0u64;

    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= steps {
            break;
        }
        if max_seconds > 0.0 && t0.elapsed().as_secs_f64() >= max_seconds {
            stop_reason = "wall_clock";
            println!(
                "# HARD WALL CLOCK hit at {:.1} s after {step} of {steps} steps; stopping here",
                t0.elapsed().as_secs_f64()
            );
            break;
        }
        app.run();
        let now = app.get_resource_ref::<SolverState>().unwrap().step;
        if now == step {
            continue; // mid-RK substep
        }
        steps_done = now;
        if !now.is_multiple_of(diag_every) && now != steps {
            continue;
        }
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let mesh = app.get_resource_ref::<PerturbedDuctMesh>().unwrap();
        if nonphysical_at.is_none()
            && !state
                .u
                .iter()
                .all(|u| u.rho.is_finite() && u.rho > 0.0 && u.rho_e.is_finite())
        {
            nonphysical_at = Some(now);
        }
        let s = measure(&mesh, &state, &eos, now, p1, p2, rho1, rho2, 10);
        // Freeze the gate once the front nears the outflow: beyond that the
        // measured "shock" is a boundary artefact, not Quirk's shock.
        if !frozen && s.x_shock >= ni as f64 - exit_margin {
            frozen = true;
            println!("# front reached the outflow margin at step {now}; gate frozen here");
        }
        if !frozen && s.dev_p > dmax {
            dmax = s.dev_p;
            dmax_at = (now, s.x_shock);
        }
        samples.push(s);
    }

    // ── Report ──────────────────────────────────────────────────────────────
    println!("#");
    println!("# step  x_shock[cells]  front_spread[cells]  dev_p  dev_rho");
    for s in &samples {
        println!(
            "{:>6}  {:>13.2}  {:>18.2}  {:>.6e}  {:>.6e}",
            s.step, s.x_shock, s.front_spread, s.dev_p, s.dev_rho
        );
    }
    if !csv.is_empty() {
        let mut out = String::from("step,x_shock_cells,front_spread_cells,dev_p,dev_rho\n");
        for s in &samples {
            out.push_str(&format!(
                "{},{:.6},{:.6},{:.9e},{:.9e}\n",
                s.step, s.x_shock, s.front_spread, s.dev_p, s.dev_rho
            ));
        }
        if let Some(dir) = std::path::Path::new(&csv).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        std::fs::write(&csv, out).unwrap_or_else(|e| panic!("cannot write {csv}: {e}"));
        println!("# wrote {csv}");
    }

    let last = samples.last().expect("no diagnostic samples");
    println!("#");
    println!("# ── result ─────────────────────────────────────────────");
    println!("# scheme: {}", scheme.label());
    println!(
        "# max transverse pressure deviation Dmax = {dmax:.6e}  (band {band:e})"
    );
    println!(
        "# worst at step {} with the front at x = {:.1} cells ({:.1} channel widths travelled)",
        dmax_at.0,
        dmax_at.1,
        (dmax_at.1 - x_shock0) / nj as f64
    );
    println!(
        "# final: step {}  front x = {:.1}  spread = {:.1} cells  dev_rho = {:.3e}",
        last.step, last.x_shock, last.front_spread, last.dev_rho
    );
    if let Some(s) = nonphysical_at {
        println!("# NOTE: state went non-physical (rho <= 0 or non-finite) by step {s}");
    }

    // ── Verdict ─────────────────────────────────────────────────────────────
    //
    // A breach of the band is a FAIL whether or not the step budget finished: an
    // instability that has already grown past the band has been *observed*, and
    // more steps can only make it worse (Quirk: "progressively worse until the
    // shock breaks down completely"). But a run that was cut short by the wall
    // clock and had *not* breached the band is **not** a PASS — it has not been
    // asked the question for long enough. It is recorded as INCOMPLETE, which is
    // neither a pass nor a widened band.
    let breached = dmax > band || nonphysical_at.is_some();
    let verdict = if breached {
        "FAIL"
    } else if stop_reason == "steps_complete" {
        "PASS"
    } else {
        "INCOMPLETE"
    };
    let wall = t0.elapsed().as_secs_f64();
    let sound_speed_key = sound_speed.key();
    println!(
        "QUIRK_RESULT: {verdict}  flux={}  sound_speed={sound_speed_key}  Dmax={dmax:.6e}  band={band:e}  steps_done={steps_done}/{steps}  stop_reason={stop_reason}  wall_s={wall:.1}  nonphysical={}",
        scheme.label(),
        nonphysical_at.map(|s| s.to_string()).unwrap_or_else(|| "no".into())
    );

    // ── One JSON per case, written the moment the case finishes ─────────────
    //
    // This file, not the stdout log, is the committed evidence: the plot stage
    // reads only these JSONs, and a sweep-level timeout therefore cannot destroy
    // the record of a case that already completed.
    if !json_path.is_empty() {
        let mut j = String::new();
        j.push_str("{\n");
        j.push_str("  \"case\": \"quirk_duct\",\n");
        j.push_str(&format!("  \"flux\": \"{}\",\n", scheme.label()));
        j.push_str(&format!("  \"flux_key\": \"{}\",\n", arg("--flux", "ausm")));
        j.push_str(&format!("  \"sound_speed\": \"{}\",\n", sound_speed.key()));
        j.push_str(&format!("  \"sound_speed_label\": \"{}\",\n", sound_speed.label()));
        j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
        j.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
        j.push_str(&format!("  \"wall_seconds\": {wall:.3},\n"));
        j.push_str(&format!("  \"max_seconds\": {max_seconds},\n"));
        j.push_str(&format!("  \"steps_requested\": {steps},\n"));
        j.push_str(&format!("  \"steps_done\": {steps_done},\n"));
        j.push_str(&format!("  \"nx\": {ni}, \"ny\": {nj},\n"));
        j.push_str(&format!("  \"eps\": {eps:e},\n"));
        j.push_str(&format!("  \"ms\": {ms}, \"gamma\": {gamma},\n"));
        j.push_str(&format!("  \"cfl\": {cfl}, \"dt\": {dt:.12e},\n"));
        j.push_str(&format!("  \"p1\": {p1:.12e}, \"p2\": {p2:.12e},\n"));
        j.push_str(&format!("  \"rho1\": {rho1:.12e}, \"rho2\": {rho2:.12e},\n"));
        j.push_str(&format!("  \"band_dmax\": {band:e},\n"));
        j.push_str(&format!("  \"dmax\": {dmax:.12e},\n"));
        j.push_str(&format!("  \"dmax_step\": {},\n", dmax_at.0));
        j.push_str(&format!("  \"dmax_front_x\": {:.6},\n", dmax_at.1));
        j.push_str(&format!(
            "  \"nonphysical_at\": {},\n",
            nonphysical_at.map(|s| s.to_string()).unwrap_or_else(|| "null".into())
        ));
        j.push_str(&format!("  \"gate_frozen\": {frozen},\n"));
        j.push_str(&format!(
            "  \"host\": \"{}\",\n",
            host_label::host_label()
        ));
        j.push_str(&format!(
            "  \"target\": \"{}\",\n",
            std::env::var("CARB_TARGET").unwrap_or_else(|_| std::env::consts::ARCH.to_string())
        ));
        j.push_str("  \"series\": [\n");
        for (k, s) in samples.iter().enumerate() {
            j.push_str(&format!(
                "    {{\"step\": {}, \"x_shock\": {:.6}, \"front_spread\": {:.6}, \"dev_p\": {:.9e}, \"dev_rho\": {:.9e}}}{}\n",
                s.step,
                s.x_shock,
                s.front_spread,
                s.dev_p,
                s.dev_rho,
                if k + 1 == samples.len() { "" } else { "," }
            ));
        }
        j.push_str("  ]\n}\n");
        if let Some(dir) = std::path::Path::new(&json_path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        std::fs::write(&json_path, j).unwrap_or_else(|e| panic!("cannot write {json_path}: {e}"));
        println!("# wrote {json_path}");
    }
    // The sweep driver reads the JSON; a FAIL here is a recorded result, not a
    // harness error, so the process still exits 0.
}

/// Declares the `riemann_flux` capability for the flux system this example wires
/// by hand (see `main`), so `CfdCorePlugin`'s contract check is satisfied without
/// pretending the mesh is structured.
struct HandWiredFluxPlugin;

impl Plugin for HandWiredFluxPlugin {
    fn build(&self, _app: &mut App) {}
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
}
