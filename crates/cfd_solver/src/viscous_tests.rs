//! Unit tests for the viscous (Navier–Stokes) operator, on analytic fields whose
//! discrete answer is **exact arithmetic**.
//!
//! These call [`assemble_viscous`] / [`viscous_face_flux`] directly on a
//! hand-built `UniformMesh` and `CfdState`, with no `App`, no boundary plugin and
//! no time integration: every cell — interior *and* ghost — is initialised from
//! the analytic field, so nothing in the measurement comes from a BC
//! approximation, a Riemann solver, or a timestep. What is left is the operator's
//! own arithmetic, and on these fields the right answer is a closed-form number
//! the test can compare against bit for bit.
//!
//! # Why these five fields
//! The operator's job is `∇·τ` in the momentum equation and
//! `∇·(τ·u) − ∇·q` in the energy equation, with
//! `τ_ij = μ(∂u_i/∂x_j + ∂u_j/∂x_i) − ⅔μ(∇·u)δ_ij` and `q = −k∇T`. Each field
//! below isolates one claim about that:
//!
//! | field | what it pins |
//! |---|---|
//! | uniform translation | Galilean invariance: no gradient ⇒ no stress, no dissipation, no flux, at *any* velocity |
//! | linear shear `u = (a y, 0, 0)` | the shear-work term `Φ = τ:∇u` is present and equals exactly `μ a²` per unit volume |
//! | linear `T` | the Fourier flux through every face is exactly `−k ∂T/∂n`, with the sign pointing hot → cold |
//! | rigid rotation | `Φ = 0`: the *symmetric* strain rate is what dissipates, not `∇u` |
//! | mixed linear field | the face flux is single-valued, so `Σ_c V_c RHS_c` telescopes to the boundary flux |
//!
//! The dissipation a test *measures* is `Φ_c = RHS_E − u_c · RHS_mom`, the split
//! of `∇·(τ·u) = u·(∇·τ) + τ:∇u` the energy equation is built on. On a linear
//! velocity field `∇·τ = 0`, so on three of these five fields `RHS_mom` is
//! identically zero and `Φ_c` is the whole energy RHS.
//!
//! # What these tests do *not* cover
//! Only uniform Cartesian meshes (graded-mesh telescoping is a separate gate),
//! only a single rank, and only linear fields — so they pin the operator's
//! *consistency and conservation*, not its order of accuracy on a curved field.
//! Nor do they exercise the immersed-boundary solid mask.

use super::*;
use cfd_eos::{thermal_conductivity, IdealGas, Viscosity};
use cfd_state::{CfdState, ConsVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};

// ─── Fixtures ────────────────────────────────────────────────────────────────

/// `γ = 3/2` and `R = 1` make `γ−1 = ½` and `T = p/ρ` exactly representable, so
/// a `prim → cons → prim` round trip of the fields below is bit-exact and the
/// cell temperatures of an isothermal field are *identical*, not merely close.
/// That is what lets these tests assert at round-off instead of at a tolerance
/// chosen to absorb EOS round-trip noise.
const GAS: IdealGas = IdealGas { gamma: 1.5, r_gas: 1.0 };
/// A dyadic `μ`, pinned (not Sutherland) so `μ` is one exact number everywhere.
const MU: f64 = 0.25;
const VISC: Viscosity = Viscosity::Constant(MU);
/// `k = μ cp / Pr` for the gas above.
fn kappa() -> f64 {
    thermal_conductivity(MU, GAS.gamma, GAS.r_gas)
}

/// `n³` cells of **unit** width with 2 ghost layers, so every cell centre and
/// every ghost centre lands on a half-integer and the spacings are exactly 1.
fn mesh(n: usize) -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: n,
        ny: n,
        nz: n,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [n as f64, n as f64, n as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    })
}

/// Build the state from an analytic `(velocity, temperature)` field at `ρ = 1`,
/// filling **every** cell including corner ghosts, and return the assembled
/// viscous RHS alongside the mesh.
fn assemble(
    m: &UniformMesh,
    field: impl Fn([f64; 3]) -> ([f64; 3], f64),
) -> CfdState {
    let n = m.n_cells_total();
    let mut u = vec![ConsVar::ZERO; n];
    for (c, slot) in u.iter_mut().enumerate() {
        let x = m.cell_centroid(c);
        let (vel, t) = field([x[0], x[1], x[2]]);
        // ρ = 1, p = ρ R T = T, so ρE = T/(γ−1) + ½|u|².
        let ke = 0.5 * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
        *slot = ConsVar::new(1.0, vel[0], vel[1], vel[2], t / (GAS.gamma - 1.0) + ke);
    }
    let mut state = CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] };
    assemble_viscous(m, &mut state, None, &GAS, &VISC, None);
    state
}

/// Every owned cell index, with its interior `(i, j, k)`.
fn interior_cells(m: &UniformMesh) -> Vec<([usize; 3], usize)> {
    let [ni, nj, nk] = m.dims();
    let mut out = Vec::new();
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                out.push(([i, j, k], m.idx(i, j, k)));
            }
        }
    }
    out
}

/// The dissipation the energy equation actually received at cell `c`:
/// `Φ = RHS_E − u·(∇·τ)`, from the split `∇·(τ·u) = u·(∇·τ) + τ:∇u`.
fn dissipation(state: &CfdState, c: usize) -> f64 {
    let vel = state.u[c].velocity();
    let r = state.rhs[c];
    r.rho_e - (vel[0] * r.rho_u + vel[1] * r.rho_v + vel[2] * r.rho_w)
}

// ─── (a) uniform translation ─────────────────────────────────────────────────

/// A uniform translation has no velocity gradient, so `τ ≡ 0`: the stress
/// divergence, the dissipation and the whole viscous energy flux must be
/// **identically** zero — not small, zero — at any velocity, on both a
/// single-cell and a 3×3×3 mesh. This is Galilean invariance of the viscous
/// operator, and it is the check a `u·(∇·τ)`-only energy term also passes, so it
/// is here as the floor the others build on rather than as the interesting case.
#[test]
fn uniform_translation_dissipates_nothing() {
    for n in [1usize, 3] {
        let m = mesh(n);
        // A deliberately large, deliberately non-axis-aligned velocity: if any
        // term in the operator failed to difference the velocity it would show
        // up here in proportion to |u|, not to a gradient.
        for vel in [[0.75, -1.5, 0.25], [1024.0, -2048.0, 512.0]] {
            let state = assemble(&m, |_| (vel, 2.0));
            for (ijk, c) in interior_cells(&m) {
                let r = state.rhs[c];
                assert_eq!(
                    (r.rho_u, r.rho_v, r.rho_w, r.rho_e),
                    (0.0, 0.0, 0.0, 0.0),
                    "n={n} cell {ijk:?} at u={vel:?}: viscous RHS must be exactly zero, got {r:?}",
                );
                assert_eq!(dissipation(&state, c), 0.0, "n={n} cell {ijk:?}: Φ must be exactly 0");
            }
        }
    }
}

// ─── (b) linear shear: the defect this goal exists to fix ────────────────────

/// Plane shear `u = (a y, 0, 0)` at uniform `ρ`, `T`.
///
/// For this field `τ_xy = τ_yx = μ a` and every other component of `τ` is zero,
/// so `∇·τ = 0` (the momentum RHS must vanish) and the dissipation is the
/// textbook `Φ = τ:∇u = τ_xy ∂u/∂y = μ a²` per unit volume — e.g. White,
/// *Viscous Fluid Flow*, 3rd ed., eq. (2-46), or Batchelor §3.4. The discrete
/// operator reproduces it exactly: the normal difference of a linear field is its
/// exact derivative, and the face-interpolated velocity `½(u_j + u_{j+1})` lands
/// exactly on `a y_{j+½}`, so the energy flux difference is exactly `μ a² Δy`.
///
/// **This is the defect.** The pre-2026-12 energy RHS was
/// `u·(∇·τ) + κ∇²T`, which on this field is `0 + 0 = 0`: viscous heating was
/// simply discarded, so a sheared flow lost kinetic energy to nowhere and the
/// operator did not conserve total energy. The test fails by exactly `μ a²` —
/// 100 % of the heating — if the shear-work term is dropped again.
#[test]
fn linear_shear_dissipates_exactly_mu_a_squared() {
    let a = 2.0;
    let expected = MU * a * a;
    for n in [1usize, 3] {
        let m = mesh(n);
        let state = assemble(&m, |x| ([a * x[1], 0.0, 0.0], 2.0));
        for (ijk, c) in interior_cells(&m) {
            let r = state.rhs[c];
            // ∇·τ = 0 for a linear field: τ is constant, so its divergence is
            // exactly zero, every component.
            assert_eq!(
                (r.rho_u, r.rho_v, r.rho_w),
                (0.0, 0.0, 0.0),
                "n={n} cell {ijk:?}: ∇·τ must be exactly zero for linear shear, got {r:?}",
            );
            // ... so the whole energy RHS is the dissipation.
            let phi = dissipation(&state, c);
            assert_eq!(phi, r.rho_e, "n={n} cell {ijk:?}: Φ should be the whole energy RHS");
            assert!(
                (phi - expected).abs() <= 8.0 * f64::EPSILON * expected,
                "n={n} cell {ijk:?}: Φ = {phi}, expected μa² = {expected} \
                 (relative error {})",
                (phi - expected).abs() / expected,
            );
        }
    }
}

/// The same measurement with the shear doubled: `Φ` must scale as `a²`, which
/// pins the *quadratic* dependence rather than just one coefficient. A term that
/// got the shear work from `u·(∇·τ)` alone would be zero at both `a`; a term that
/// accidentally carried `μ a` or `μ|a|³` would not quadruple.
#[test]
fn shear_dissipation_scales_quadratically() {
    let m = mesh(3);
    let phi = |a: f64| {
        let state = assemble(&m, move |x| ([a * x[1], 0.0, 0.0], 2.0));
        dissipation(&state, m.idx(1, 1, 1))
    };
    let (p1, p2) = (phi(2.0), phi(4.0));
    assert!((p1 - MU * 4.0).abs() <= 8.0 * f64::EPSILON * MU * 4.0, "Φ(a=2) = {p1}");
    assert!((p2 - MU * 16.0).abs() <= 8.0 * f64::EPSILON * MU * 16.0, "Φ(a=4) = {p2}");
    assert!((p2 / p1 - 4.0).abs() <= 1e-14, "Φ must scale as a²: ratio {}", p2 / p1);
}

// ─── (c) Fourier conduction ──────────────────────────────────────────────────

/// A linear temperature field `T = T₀ + b x` at rest.
///
/// Two independent claims, both exact:
///
/// 1. The conductive flux through **every** face is exactly `−k ∂T/∂n`: `−k b`
///    through an x-face, and exactly zero through a y- or z-face. The sign is
///    checked against the direction of heat flow — `T` increases along `+x`, so
///    `q_x < 0`: heat travels toward `−x`, from hot to cold, as Fourier's law
///    requires. A sign error here would make conduction *anti*-diffusive, and no
///    test of `∇·q` alone can see it (`∇·q` is zero either way on a linear field).
/// 2. `∇·q = 0` on a linear field, so the energy RHS is exactly zero even though
///    both faces carry a large flux — the operator telescopes.
#[test]
fn linear_temperature_gives_exact_fourier_flux() {
    let (t0, b) = (2.0, 0.5);
    let k = kappa();
    for n in [1usize, 3] {
        let m = mesh(n);
        let state = assemble(&m, |x| ([0.0; 3], t0 + b * x[0]));
        let cells = viscous_cell_states(&m, &state.u, None, &GAS, &VISC);
        let coord = axis_centre_coords(&m);
        let ng = m.n_ghost();

        for (ijk, c) in interior_cells(&m) {
            // Energy RHS: ∇·q of a linear T is zero, exactly.
            let r = state.rhs[c];
            assert_eq!(
                (r.rho_u, r.rho_v, r.rho_w, r.rho_e),
                (0.0, 0.0, 0.0, 0.0),
                "n={n} cell {ijk:?}: a linear T at rest has zero viscous RHS, got {r:?}",
            );

            // Every face of this cell, in both directions.
            let raw = [ijk[0] + ng, ijk[1] + ng, ijk[2] + ng];
            for axis in 0..3 {
                let expected = if axis == 0 { -k * b } else { 0.0 };
                for hi in [false, true] {
                    let mut nraw = raw;
                    nraw[axis] = if hi { raw[axis] + 1 } else { raw[axis] - 1 };
                    let nb = m.idx_raw(nraw[0], nraw[1], nraw[2]);
                    let r_axis = raw[axis];
                    let (lo_s, hi_s, h) = if hi {
                        (c, nb, coord[axis][r_axis + 1] - coord[axis][r_axis])
                    } else {
                        (nb, c, coord[axis][r_axis] - coord[axis][r_axis - 1])
                    };
                    let f = viscous_face_flux(axis, &cells[lo_s], &cells[hi_s], h);
                    assert_eq!(
                        f.heat, expected,
                        "n={n} cell {ijk:?} axis {axis} hi={hi}: q = {} must be exactly \
                         −k ∂T/∂x_{axis} = {expected}",
                        f.heat,
                    );
                    // The stress is zero at rest, so the energy flux *is* −q.
                    assert_eq!(f.stress, [0.0; 3], "fluid at rest carries no stress");
                    assert_eq!(f.energy, -expected, "energy flux must be −q");
                }
            }
        }

        // Sign, stated as physics rather than as arithmetic: T rises along +x, so
        // the heat flux through an x-face points along −x, hot → cold.
        let c = m.idx(0, 0, 0);
        let nb = m.idx_raw(ng + 1, ng, ng);
        let h = coord[0][ng + 1] - coord[0][ng];
        let f = viscous_face_flux(0, &cells[c], &cells[nb], h);
        assert!(cells[nb].t > cells[c].t, "the +x neighbour is the hotter cell");
        assert!(f.heat < 0.0, "heat must flow from the hot side toward −x, got q_x = {}", f.heat);
        assert!((f.heat.abs() - k * b).abs() <= 8.0 * f64::EPSILON * k * b, "|q| must be k·b");
    }
}

// ─── (d) rigid rotation ──────────────────────────────────────────────────────

/// Rigid-body rotation `u = ω ẑ × r = (−ω y, ω x, 0)`.
///
/// A rigid motion deforms nothing, so its strain-rate tensor
/// `S = ½(∇u + ∇uᵗ)` is identically zero and a Newtonian fluid in rigid rotation
/// must dissipate **nothing** — the second-law statement that `Φ = 2μ S:S` is a
/// function of the *symmetric* part of `∇u` only. Here `∂u_x/∂y = −ω` and
/// `∂u_y/∂x = +ω` cancel exactly, so `τ ≡ 0` and the entire viscous RHS is zero.
///
/// This is the test that forces the stress to be the real Newtonian one. Assemble
/// the energy flux from `τ_ij = μ ∂u_i/∂x_j` — the transpose-free "Laplacian"
/// stress, which gives the same `∇·τ = μ∇²u` for an incompressible flow and is
/// therefore easy to mistake for equivalent — and the dissipation comes out as
/// `μ|∇u|² = 2μω² ≠ 0`: a rigidly rotating fluid would heat up forever. With
/// `μ = 1/4` and `ω = 1/2` that wrong answer is `0.125`, so this assertion does
/// not merely tighten a tolerance, it rejects a different stress model.
#[test]
fn rigid_rotation_dissipates_nothing() {
    let omega = 0.5;
    for n in [1usize, 3] {
        let m = mesh(n);
        let state = assemble(&m, |x| ([-omega * x[1], omega * x[0], 0.0], 2.0));
        for (ijk, c) in interior_cells(&m) {
            let r = state.rhs[c];
            assert_eq!(
                (r.rho_u, r.rho_v, r.rho_w, r.rho_e),
                (0.0, 0.0, 0.0, 0.0),
                "n={n} cell {ijk:?}: rigid rotation must give an exactly zero viscous RHS, \
                 got {r:?} (τ:∇u = 2μω² = {} if the stress is not symmetrised)",
                2.0 * MU * omega * omega,
            );
            assert_eq!(
                dissipation(&state, c),
                0.0,
                "n={n} cell {ijk:?}: Φ must be exactly 0 under rigid rotation",
            );
        }
    }
}

// ─── (e) single-valued faces ⇒ the operator telescopes ───────────────────────

/// A mixed linear field in which every component of `τ` and `q` is non-zero, so
/// nothing below is satisfied by cancellation.
fn mixed_field(x: [f64; 3]) -> ([f64; 3], f64) {
    (
        [2.0 * x[1] + 0.5 * x[2], -1.5 * x[0] + 0.25 * x[2], 0.75 * x[0] - 1.0 * x[1]],
        // Deliberately *quadratic* in x: a linear T has `∇·q = 0`, so it could not
        // show that the conductive term reaches the energy RHS at all.
        20.0 + 0.25 * x[0] - 0.5 * x[1] + 0.125 * x[2] + 0.0625 * x[0] * x[0],
    )
}

/// The flux through a shared face is **one number**, read with opposite signs by
/// the two cells that own it.
///
/// Two things are checked. First, the centre-to-centre distance `h` the low cell
/// computes for its high face is *bitwise* the one the high cell computes for its
/// low face, so neither side can build a different face from the same geometry.
/// Second — and this is the part that is not true by construction — the viscous
/// RHS the operator actually wrote is reproduced *bitwise* from
/// [`viscous_cell_states`] + [`viscous_face_flux`] alone, as
/// `(F₊ − F₋)/Δx` summed over the three axes. Together those say the operator is
/// the difference of single-valued face fluxes, which is what makes the flux
/// antisymmetric across a face and the operator telescope. A per-cell stencil
/// that evaluated a face differently depending on which cell asked would fail the
/// reconstruction.
#[test]
fn shared_face_flux_is_single_valued() {
    let m = mesh(3);
    let state = assemble(&m, mixed_field);
    let cells = viscous_cell_states(&m, &state.u, None, &GAS, &VISC);
    let coord = axis_centre_coords(&m);
    let ng = m.n_ghost();
    let [ni, nj, nk] = m.dims();

    // (1) the shared geometry agrees bitwise from both sides.
    let mut shared = 0;
    for axis in 0..3 {
        let n_axis = [ni, nj, nk][axis];
        for (ijk, _) in interior_cells(&m) {
            if ijk[axis] + 1 >= n_axis {
                continue; // that face is on the domain boundary, not shared
            }
            let raw = [ijk[0] + ng, ijk[1] + ng, ijk[2] + ng];
            // As the low cell computes its high face, and as the high cell (raw
            // index one step along `axis`) computes its low face.
            let (r, rp) = (raw[axis], raw[axis] + 1);
            let h_from_lo = coord[axis][r + 1] - coord[axis][r];
            let h_from_hi = coord[axis][rp] - coord[axis][rp - 1];
            assert_eq!(h_from_lo, h_from_hi, "axis {axis} face {ijk:?}: h must agree bitwise");
            shared += 1;
        }
    }
    assert_eq!(shared, 3 * 2 * 3 * 3, "expected every shared face to be visited");

    // (2) the written RHS is exactly the flux difference of those faces.
    for (ijk, c) in interior_cells(&m) {
        let raw = [ijk[0] + ng, ijk[1] + ng, ijk[2] + ng];
        let mut rebuilt = ConsVar::ZERO;
        let mut live = false;
        for axis in 0..3 {
            let r = raw[axis];
            let mut lo_raw = raw;
            let mut hi_raw = raw;
            lo_raw[axis] -= 1;
            hi_raw[axis] += 1;
            let c_lo = m.idx_raw(lo_raw[0], lo_raw[1], lo_raw[2]);
            let c_hi = m.idx_raw(hi_raw[0], hi_raw[1], hi_raw[2]);
            let f_lo =
                viscous_face_flux(axis, &cells[c_lo], &cells[c], coord[axis][r] - coord[axis][r - 1]);
            let f_hi =
                viscous_face_flux(axis, &cells[c], &cells[c_hi], coord[axis][r + 1] - coord[axis][r]);
            let inv_w = 1.0 / m.spacing(axis, ijk[axis]);
            rebuilt.rho_u += (f_hi.stress[0] - f_lo.stress[0]) * inv_w;
            rebuilt.rho_v += (f_hi.stress[1] - f_lo.stress[1]) * inv_w;
            rebuilt.rho_w += (f_hi.stress[2] - f_lo.stress[2]) * inv_w;
            rebuilt.rho_e += (f_hi.energy - f_lo.energy) * inv_w;
            live |= f_hi.heat != 0.0 && f_hi.stress.iter().any(|s| *s != 0.0);
        }
        assert!(live, "cell {ijk:?} should sit on live faces for this to mean anything");
        assert_eq!(
            state.rhs[c], rebuilt,
            "cell {ijk:?}: the operator must be the face-flux difference, bitwise",
        );
    }
}

/// The operator is a discrete divergence, so it telescopes:
/// `Σ_c V_c RHS_c` equals the net flux through the **domain boundary** only, with
/// every interior face cancelling against itself.
///
/// This is the conservation statement that the shear-work term had to satisfy and
/// the pre-2026-12 energy RHS did not: with `Φ` missing, the left-hand side
/// carries `−Σ_c V_c Φ_c` of unaccounted energy while the boundary flux is
/// unchanged, so the two sides differ by the whole dissipated power. The boundary
/// flux on the right is computed here from [`viscous_face_flux`] on the ghost
/// states, independently of the loop that filled `rhs`.
#[test]
fn volume_integral_telescopes_to_the_boundary_flux() {
    let m = mesh(3);
    let state = assemble(&m, mixed_field);
    let cells = viscous_cell_states(&m, &state.u, None, &GAS, &VISC);
    let coord = axis_centre_coords(&m);
    let ng = m.n_ghost();
    let dims = m.dims();

    // Σ_c V_c RHS_c over owned cells.
    let mut volume = [0.0f64; 4];
    for (_, c) in interior_cells(&m) {
        let v = m.cell_volume(c);
        let r = state.rhs[c];
        volume[0] += v * r.rho_u;
        volume[1] += v * r.rho_v;
        volume[2] += v * r.rho_w;
        volume[3] += v * r.rho_e;
    }

    // Net outward flux through the domain boundary: +A·F on the high side of each
    // axis, −A·F on the low side.
    let mut boundary = [0.0f64; 4];
    let mut scale = 0.0f64;
    for axis in 0..3 {
        for (ijk, c) in interior_cells(&m) {
            let raw = [ijk[0] + ng, ijk[1] + ng, ijk[2] + ng];
            let area = m.cell_volume(c) / m.spacing(axis, ijk[axis]);
            for hi in [false, true] {
                let on_boundary = if hi { ijk[axis] + 1 == dims[axis] } else { ijk[axis] == 0 };
                if !on_boundary {
                    continue;
                }
                let mut nraw = raw;
                nraw[axis] = if hi { raw[axis] + 1 } else { raw[axis] - 1 };
                let nb = m.idx_raw(nraw[0], nraw[1], nraw[2]);
                let r_axis = raw[axis];
                let (lo_s, hi_s, h) = if hi {
                    (c, nb, coord[axis][r_axis + 1] - coord[axis][r_axis])
                } else {
                    (nb, c, coord[axis][r_axis] - coord[axis][r_axis - 1])
                };
                let f = viscous_face_flux(axis, &cells[lo_s], &cells[hi_s], h);
                let sign = if hi { 1.0 } else { -1.0 };
                for (comp, s) in f.stress.iter().enumerate() {
                    boundary[comp] += sign * area * *s;
                }
                boundary[3] += sign * area * f.energy;
                scale = scale.max(area * f.energy.abs());
            }
        }
    }

    for (i, name) in ["x-momentum", "y-momentum", "z-momentum", "energy"].iter().enumerate() {
        let residual = (volume[i] - boundary[i]).abs();
        assert!(
            residual <= 1e-12 * scale.max(1.0),
            "{name}: Σ V·RHS = {} but the boundary flux is {} (residual {residual}, \
             round-off scale {scale})",
            volume[i],
            boundary[i],
        );
    }
    assert!(scale > 0.0, "the boundary flux must be non-trivial for this to mean anything");
}

/// The shear-work and conduction terms are **both** in the energy flux, and
/// neither is standing in for the other.
///
/// On the mixed field, run the operator twice: once as is, and once with the
/// temperature flattened to a constant so conduction is exactly switched off. The
/// difference is the conductive part; what is left is the mechanical part. Both
/// must be non-zero, and the full energy RHS must be their sum — which is the
/// claim "the shear-work term `τ:∇u` and the Fourier term are not both assembled"
/// was the measured defect against.
#[test]
fn energy_flux_carries_both_shear_work_and_conduction() {
    let m = mesh(3);
    let c = m.idx(1, 1, 1);

    let full = assemble(&m, mixed_field).rhs[c].rho_e;
    let mechanical = assemble(&m, |x| (mixed_field(x).0, 2.0)).rhs[c].rho_e;
    let conductive = assemble(&m, |x| ([0.0; 3], mixed_field(x).1)).rhs[c].rho_e;

    assert!(mechanical != 0.0, "the mechanical (τ·u) part of the energy flux must be present");
    assert!(conductive != 0.0, "the conductive (−q) part of the energy flux must be present");
    // The operator is linear in (u, T) up to the quadratic τ·u coupling, and with
    // μ pinned and ρ uniform the two parts simply add.
    assert!(
        (full - (mechanical + conductive)).abs() <= 1e-10 * full.abs().max(1.0),
        "energy RHS {full} should be mechanical {mechanical} + conductive {conductive}",
    );
}

/// The dissipation is a *source*: `Φ ≥ 0` for any velocity field, because
/// `Φ = 2μ S:S − ⅔μ(∇·u)²` is non-negative for a Newtonian fluid under Stokes'
/// hypothesis. Sampled over a family of linear fields (where `∇·τ = 0`, so `Φ` is
/// the whole energy RHS), including purely dilatational ones where the `−⅔μ(∇·u)²`
/// term is largest relative to `2μ S:S`.
#[test]
fn dissipation_is_never_negative() {
    let m = mesh(3);
    let c = m.idx(1, 1, 1);
    // (gradient matrix rows) → u_i = Σ_j g[i][j] x_j
    let grads: [[[f64; 3]; 3]; 5] = [
        [[0.0, 2.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], // simple shear
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], // isotropic expansion
        [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]], // isotropic compression
        [[1.0, 0.0, 0.0], [0.0, -0.5, 0.0], [0.0, 0.0, -0.5]], // pure strain, ∇·u = 0
        [[0.5, 2.0, -1.0], [1.5, -0.25, 0.75], [-2.0, 0.125, 1.0]], // generic
    ];
    for (n, g) in grads.iter().enumerate() {
        let state = assemble(&m, |x| {
            let mut vel = [0.0f64; 3];
            for i in 0..3 {
                for j in 0..3 {
                    vel[i] += g[i][j] * x[j];
                }
            }
            (vel, 2.0)
        });
        let phi = dissipation(&state, c);
        // Isotropic dilatation is the equality case: `2μ S:S = ⅔μ(∇·u)²` exactly,
        // so Φ is zero there up to the round-off of the ⅔ factor — hence a
        // round-off floor rather than a bare `>= 0`.
        assert!(phi >= -1e-12, "field {n}: Φ = {phi} must not be negative");
    }
}

// ─── Halo-exchanged gradients: bitwise decomposition invariance ──────────────
//
// The two tests below emulate a one-cell-deep rank boundary *without MPI*, which
// is what lets a plain `cargo test` cover the property the MPI gate in
// `examples/bench_viscous_ranks` measures for real.
//
// The trick: build two meshes over the same analytic field —
//
//   * `inner`, `n³` cells over `[0, n]³` with 2 ghost layers, and
//   * `outer`, `(n+2)³` cells over `[-1, n+1]³` with 2 ghost layers,
//
// chosen so that every cell of `inner` (interior *and* first ghost layer) has a
// cell of `outer` at the **same centroid**. `outer` is the serial reference: its
// first-ghost-layer cells are *owned*, so it forms a full centred gradient there,
// exactly as the neighbour rank does in a decomposed run. Copying those tensors
// into `inner`'s six face slabs is precisely what the halo exchange delivers.
//
// All coordinates here are integers and half-integers and every spacing is
// exactly 1, so "the same centroid" is bit-exact, not approximate, and the two
// assemblies are comparable bit for bit.

/// The `(n+2)³` reference mesh over `[-1, n+1]³`: unit cells, 2 ghost layers,
/// centred so `outer` raw index `r + 1` has the same centroid as `inner` raw `r`.
fn outer_mesh(n: usize) -> UniformMesh {
    UniformMesh::from_config(&UniformMeshConfig {
        nx: n + 2,
        ny: n + 2,
        nz: n + 2,
        ng: 2,
        bounds_lo: [-1.0, -1.0, -1.0],
        bounds_hi: [n as f64 + 1.0, n as f64 + 1.0, n as f64 + 1.0],
        y_edges: None,
        z_edges: None,
    })
}

/// A field with **live mixed derivatives**: `∂u_x/∂y` varies with `x`, so the two
/// cells either side of an `x`-face have *different* tangential gradients and the
/// two-sided average differs from the one-sided fallback at `O(h)`.
///
/// A linear field would not do: there the centred gradient is the same constant
/// in every cell, so averaging it with itself hides the defect entirely. This is
/// the discretely 3-D Taylor–Green velocity plus a non-separable temperature.
fn mixed_derivative_field(x: [f64; 3]) -> ([f64; 3], f64) {
    const K: f64 = 0.3;
    let (sx, cx) = ((K * x[0]).sin(), (K * x[0]).cos());
    let (sy, cy) = ((K * x[1]).sin(), (K * x[1]).cos());
    let (sz, cz) = ((K * x[2]).sin(), (K * x[2]).cos());
    (
        [sx * cy * cz, -cx * sy * cz, 0.25 * sx * sy * sz],
        2.0 + 0.25 * cx * cy * cz,
    )
}

/// Fill every cell of `m` from an analytic `(velocity, temperature)` field.
fn analytic_state(m: &UniformMesh, field: impl Fn([f64; 3]) -> ([f64; 3], f64)) -> CfdState {
    let n = m.n_cells_total();
    let mut u = vec![ConsVar::ZERO; n];
    for (c, slot) in u.iter_mut().enumerate() {
        let x = m.cell_centroid(c);
        let (vel, t) = field([x[0], x[1], x[2]]);
        let ke = 0.5 * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
        *slot = ConsVar::new(1.0, vel[0], vel[1], vel[2], t / (GAS.gamma - 1.0) + ke);
    }
    CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] }
}

/// Per-axis raw index triple of a cell, recovered from the flat index.
fn raw_ijk(m: &UniformMesh, c: usize) -> [usize; 3] {
    let [_, nj, nk] = m.total_dims();
    [c / (nj * nk), (c / nk) % nj, c % nk]
}

/// Build the gradient store an MPI halo would hand `inner`: `outer`'s centred
/// tensors, copied into `inner`'s six **axis-face slabs** only.
///
/// Deliberately *not* the corner/edge ghosts — those are what FIELD's face-only
/// halo cannot deliver, and the point of this emulation is that the operator does
/// not need them.
fn halo_gradients(inner: &UniformMesh, outer: &UniformMesh, outer_u: &[ConsVar]) -> ViscousGradients {
    let mut outer_grads = ViscousGradients::default();
    compute_viscous_gradients(outer, outer_u, None, &mut outer_grads);

    let ng = inner.n_ghost();
    let [ni, nj, nk] = inner.dims();
    let hi = [ng + ni, ng + nj, ng + nk]; // first high-side ghost layer, per axis
    let mut grads = ViscousGradients::default();
    grads.reset(inner.n_cells_total());
    let mut slab_cells = 0usize;
    for c in 0..inner.n_cells_total() {
        let r = raw_ijk(inner, c);
        // Exactly one axis in its first ghost layer, the other two interior:
        // that is the definition of a face slab.
        let on_face: Vec<usize> = (0..3)
            .filter(|&d| r[d] == ng - 1 || r[d] == hi[d])
            .collect();
        let interior_elsewhere = (0..3)
            .filter(|&d| !on_face.contains(&d))
            .all(|d| r[d] >= ng && r[d] < hi[d]);
        if on_face.len() != 1 || !interior_elsewhere {
            continue;
        }
        let oc = outer.idx_raw(r[0] + 1, r[1] + 1, r[2] + 1);
        // Same centroid, bit for bit — the premise of the whole emulation.
        assert_eq!(inner.cell_centroid(c), outer.cell_centroid(oc));
        let g = outer_grads
            .tensor(oc)
            .expect("outer mesh owns inner's first ghost layer, so it has a gradient there");
        grads.set_tensor(c, g);
        slab_cells += 1;
    }
    assert_eq!(slab_cells, 6 * ni * nj, "six n² face slabs");
    grads
}

#[test]
fn halo_gradients_make_the_operator_bitwise_decomposition_invariant() {
    let n = 6;
    let inner = mesh(n);
    let outer = outer_mesh(n);
    let outer_state = analytic_state(&outer, mixed_derivative_field);
    let grads = halo_gradients(&inner, &outer, &outer_state.u);

    // Reference: the "serial" assembly on the larger mesh.
    let mut reference = analytic_state(&outer, mixed_derivative_field);
    assemble_viscous(&outer, &mut reference, None, &GAS, &VISC, None);

    // The "decomposed" assembly: `inner` sees its neighbour only through the
    // exchanged gradient tensor.
    let mut decomposed = analytic_state(&inner, mixed_derivative_field);
    assemble_viscous(&inner, &mut decomposed, None, &GAS, &VISC, Some(&grads));

    for ([i, j, k], c) in interior_cells(&inner) {
        let oc = outer.idx(i + 1, j + 1, k + 1);
        let (got, want) = (decomposed.rhs[c], reference.rhs[oc]);
        // Bitwise. The tolerance is zero and is stated as zero: both assemblies
        // visit the same faces in the same axis order with the same operands, so
        // there is no reassociation left to absorb.
        assert_eq!(
            got, want,
            "cell ({i},{j},{k}) viscous RHS is not bitwise invariant: {got:?} vs {want:?}"
        );
    }
}

#[test]
fn without_halo_gradients_the_boundary_layer_moves_by_order_h() {
    // The negative control for the test above: the same comparison with the
    // gradient exchange suppressed must *fail*, and fail by a truncation-sized
    // amount rather than by round-off — otherwise the test above proves nothing.
    let n = 6;
    let inner = mesh(n);
    let outer = outer_mesh(n);

    let mut reference = analytic_state(&outer, mixed_derivative_field);
    assemble_viscous(&outer, &mut reference, None, &GAS, &VISC, None);
    let mut one_sided = analytic_state(&inner, mixed_derivative_field);
    assemble_viscous(&inner, &mut one_sided, None, &GAS, &VISC, None);

    let mut worst = 0.0f64;
    for ([i, j, k], c) in interior_cells(&inner) {
        let oc = outer.idx(i + 1, j + 1, k + 1);
        let d = one_sided.rhs[c] - reference.rhs[oc];
        for v in [d.rho_u, d.rho_v, d.rho_w, d.rho_e] {
            worst = worst.max(v.abs());
        }
    }
    println!("one-sided vs two-sided tangential gradient: max |Δ RHS| = {worst:e}");
    // Orders above the round-off floor of the bitwise test, i.e. a genuine O(h)
    // truncation difference, not reassociation noise.
    assert!(
        worst > 1e-3,
        "one-sided tangential gradients must differ from the two-sided reference by \
         O(h), got {worst:e} — if this is round-off the invariance test is vacuous"
    );
}
