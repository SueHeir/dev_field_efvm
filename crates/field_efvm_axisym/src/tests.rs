//! Unit tests for the r–z metrics and the hoop source, against hand-computed
//! cylindrical geometry. These are the cheap checks the examples' gates rely on;
//! the examples add the physics validation.

use crate::{AxisSymmetry, AxisymmetricMesh, AxisymmetricMetrics, SlipWallOriented};
use field_efvm_boundary::BoundaryCondition;
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_state::{ConsVar, PrimVar};
use field_core::{BoundarySide, FvMesh, StructuredMesh, UniformMeshConfig};

const PI: f64 = std::f64::consts::PI;
const TAU: f64 = std::f64::consts::TAU;

/// 4 axial × 4 radial cells, `z ∈ [0,1]`, `r ∈ [0,1]` ⇒ Δz = Δr = 0.25, axis
/// included.
fn cfg(nx: usize, ny: usize) -> UniformMeshConfig {
    UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

#[test]
fn cell_volume_is_the_exact_annulus() {
    let m = AxisymmetricMesh::new(&cfg(4, 4), 0.0);
    let (dz, dr) = (0.25, 0.25);
    for j in 0..4 {
        let c = m.idx(0, j, 0);
        let r_lo = j as f64 * dr;
        let r_hi = r_lo + dr;
        let exact = PI * (r_hi * r_hi - r_lo * r_lo) * dz;
        assert!(
            (m.cell_volume(c) - exact).abs() <= 1e-15 * exact,
            "j={j}: got {}, exact annulus {exact}",
            m.cell_volume(c),
        );
    }
    // The axis row's radius is Δr/2, not 0.
    assert!((m.cell_radius(m.idx(0, 0, 0)) - 0.5 * dr).abs() < 1e-15);
}

#[test]
fn face_areas_are_exact_and_the_axis_face_is_identically_zero() {
    let m = AxisymmetricMesh::new(&cfg(4, 4), 0.0);
    let (dz, dr) = (0.25_f64, 0.25_f64);
    // The wrapper delegates topology to the logical mesh, so the two face
    // streams are the same sequence; pairing them both classifies each face by
    // its logical axis (which a zero cylindrical area would hide) and pins the
    // ordering correspondence the wrapper depends on.
    let mut logical: Vec<[f64; 3]> = Vec::new();
    m.logical().for_each_face(&mut |f| logical.push(f.area_normal));
    let mut k = 0usize;
    let mut axis_face_seen = false;
    m.for_each_face(&mut |f| {
        let lan = logical[k];
        k += 1;
        let axis = if lan[0] != 0.0 {
            0
        } else if lan[1] != 0.0 {
            1
        } else {
            2
        };
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        match axis {
            // Axial (z-normal) face: an annulus between the cell's radial edges.
            0 => {
                let r_c = f.centroid[1];
                let (r_lo, r_hi) = (r_c - 0.5 * dr, r_c + 0.5 * dr);
                let exact = PI * (r_hi * r_hi - r_lo * r_lo);
                assert!(an[1] == 0.0 && an[2] == 0.0, "axial face normal must be +-z, got {an:?}");
                assert!((area - exact).abs() <= 1e-14 * exact, "axial face {area} vs {exact}");
            }
            // Radial (r-normal) face: a cylinder of radius r_f, height dz.
            1 => {
                let r_f = f.centroid[1];
                let exact = TAU * r_f * dz;
                assert!(an[0] == 0.0 && an[2] == 0.0, "unsheared radial normal must be +-r");
                assert!(
                    (area - exact).abs() <= 1e-14 * exact.max(1.0),
                    "radial face {area} vs {exact}",
                );
                if r_f.abs() < 1e-15 {
                    axis_face_seen = true;
                    assert_eq!(area, 0.0, "the face on r = 0 must have identically zero area");
                }
            }
            // Azimuthal face: integrated out.
            _ => assert_eq!(area, 0.0, "azimuthal face must have zero area, got {an:?}"),
        }
    });
    assert_eq!(k, logical.len(), "the wrapper must emit exactly the logical mesh's faces");
    assert!(axis_face_seen, "the mesh must emit the r = 0 face (it is the axis boundary face)");
}

#[test]
fn sheared_cell_volume_and_face_closure_match_hand_geometry() {
    // 30-degree cone: shear = tan 30.
    let theta = 30.0_f64.to_radians();
    let shear = theta.tan();
    let m = AxisymmetricMesh::new(&cfg(4, 4), shear);
    let (dx, dy) = (0.25_f64, 0.25_f64);

    for i in 0..4 {
        for j in 0..4 {
            let c = m.idx(i, j, 0);
            // Volume = 2π r_centroid ΔA, with r measured through the shear.
            let lc = m.cell_centroid(c);
            let r_c = lc[1] + shear * lc[0];
            let exact = TAU * r_c * dx * dy;
            assert!(
                (m.cell_volume(c) - exact).abs() <= 1e-14 * exact,
                "i={i} j={j}: {} vs {exact}",
                m.cell_volume(c),
            );
        }
    }

    // Geometric closure: for every owned cell, Σ A·n̂ over its faces must equal
    // (0, 2π ΔA, 0) — zero in z (a closed surface in a translation-invariant
    // direction) and exactly the hoop term in r. This is the discrete identity
    // the hoop source cancels against; see `crate::source`.
    let n = m.n_cells_total();
    let mut sum = vec![[0.0f64; 3]; n];
    m.for_each_face(&mut |f| {
        for (s, &an) in sum[f.owner].iter_mut().zip(&f.area_normal) {
            *s += an;
        }
        if f.patch.is_none() && m.is_local_cell(f.other) {
            for (s, &an) in sum[f.other].iter_mut().zip(&f.area_normal) {
                *s -= an;
            }
        }
    });
    let hoop = TAU * dx * dy;
    for (c, s) in sum.iter().enumerate() {
        if !m.is_local_cell(c) {
            continue;
        }
        assert!(s[0].abs() < 1e-13 * hoop, "cell {c}: Σ A n_z = {} ≠ 0", s[0]);
        assert!(
            (s[1] - hoop).abs() < 1e-13 * hoop,
            "cell {c}: Σ A n_r = {} ≠ 2π ΔA = {hoop}",
            s[1],
        );
    }
}

/// The central claim of the formulation: with exact `2π r̄` metrics and a `p/r_c`
/// source, a uniform state has **identically zero** RHS, cell by cell, including
/// the cell that touches the axis — not merely `O(Δr²)`.
///
/// Done here by hand (face sum + source) rather than through the App, so the
/// failure, if any, is localised to the metric. Gate 1 of
/// `examples/bench_axisymmetric` does the same thing through the real solver.
#[test]
fn uniform_state_has_zero_residual_including_the_axis_row() {
    for shear in [0.0, 0.25, 30.0_f64.to_radians().tan()] {
        let m = AxisymmetricMesh::new(&cfg(6, 6), shear);
        let eos = IdealGas::air();
        // Free stream along the axis, plus a quiescent case.
        for (u_z, p) in [(900.0_f64, 5.0e4_f64), (0.0, 1.0e5)] {
            let u = eos.prim_to_cons(&PrimVar::new(0.8, u_z, 0.0, 0.0, p, p / (0.8 * 287.058)));
            let n = m.n_cells_total();
            let mut rhs = vec![ConsVar::ZERO; n];
            m.for_each_face(&mut |f| {
                let an = f.area_normal;
                let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
                if area == 0.0 {
                    return;
                }
                let nhat = [an[0] / area, an[1] / area, an[2] / area];
                // Exact physical Euler flux of the uniform state through n̂ (a
                // consistent Riemann solver returns this when both sides agree).
                let un = u_z * nhat[0];
                let fl = ConsVar::new(
                    u.rho * un,
                    u.rho_u * un + p * nhat[0],
                    u.rho_v * un + p * nhat[1],
                    u.rho_w * un + p * nhat[2],
                    (u.rho_e + p) * un,
                );
                rhs[f.owner] -= fl * (area / m.cell_volume(f.owner));
                if f.patch.is_none() && m.is_local_cell(f.other) {
                    rhs[f.other] += fl * (area / m.cell_volume(f.other));
                }
            });
            for (c, r) in rhs.iter_mut().enumerate() {
                if !m.is_local_cell(c) {
                    continue;
                }
                r.rho_v += p / m.cell_radius(c);
                let scale = (u.rho * u_z.abs().max(1.0)).max(p) / 1.0e-3;
                for (name, v) in [
                    ("rho", r.rho),
                    ("rho_u", r.rho_u),
                    ("rho_v", r.rho_v),
                    ("rho_w", r.rho_w),
                    ("rho_e", r.rho_e),
                ] {
                    assert!(
                        v.abs() < 1e-11 * scale,
                        "shear={shear} u_z={u_z} cell={c}: {name} residual {v} is not round-off \
                         (scale {scale})",
                    );
                }
            }
        }
    }
}

#[test]
fn axis_bc_reflects_radial_and_azimuthal_momentum() {
    let eos = IdealGas::air();
    let interior = eos.prim_to_cons(&PrimVar::new(1.2, 100.0, 50.0, 25.0, 1.0e5, 290.0));
    let g = AxisSymmetry.ghost(&interior, BoundarySide::YLo, &eos);
    assert_eq!(g.rho, interior.rho);
    assert_eq!(g.rho_u, interior.rho_u);
    assert_eq!(g.rho_v, -interior.rho_v);
    assert_eq!(g.rho_w, -interior.rho_w);
    assert_eq!(g.rho_e, interior.rho_e);
}

#[test]
fn oriented_slip_wall_zeroes_the_interpolated_normal_velocity() {
    let eos = IdealGas::air();
    let theta = 20.0_f64.to_radians();
    let bc = SlipWallOriented::cone_surface(theta);
    // A free stream along +z hitting a 20-degree cone surface.
    let interior = eos.prim_to_cons(&PrimVar::new(1.0, 700.0, 30.0, 0.0, 1.0e5, 348.3));
    let g = bc.ghost(&interior, BoundarySide::YLo, &eos);
    let n = bc.normal();
    let mn_i = interior.rho_u * n[0] + interior.rho_v * n[1] + interior.rho_w * n[2];
    let mn_g = g.rho_u * n[0] + g.rho_v * n[1] + g.rho_w * n[2];
    assert!((mn_i + mn_g).abs() < 1e-10, "normal momentum must flip: {mn_i} vs {mn_g}");
    // Tangential component preserved.
    let t = [n[1], -n[0], 0.0];
    let mt_i = interior.rho_u * t[0] + interior.rho_v * t[1];
    let mt_g = g.rho_u * t[0] + g.rho_v * t[1];
    assert!((mt_i - mt_g).abs() < 1e-10, "tangential momentum must be preserved");
    // Density and total energy untouched ⇒ pressure is reflected too.
    assert_eq!(g.rho, interior.rho);
    assert!((eos.pressure(&g) - eos.pressure(&interior)).abs() < 1e-6);
}

#[test]
#[should_panic(expected = "nz == 1")]
fn rejects_a_three_dimensional_logical_grid() {
    let mut c = cfg(4, 4);
    c.nz = 8;
    let _ = AxisymmetricMesh::new(&c, 0.0);
}

#[test]
#[should_panic(expected = "radial lower bound")]
fn rejects_a_negative_radial_bound() {
    let mut c = cfg(4, 4);
    c.bounds_lo[1] = -0.5;
    let _ = AxisymmetricMesh::new(&c, 0.0);
}

// ─── RotatedFlux ─────────────────────────────────────────────────────────────

/// Rotational invariance, tested rather than assumed: for an axis-aligned
/// normal, `RotatedFlux` must reproduce the directional scheme (bit-for-bit, via
/// its fast path), and for a rotated normal it must reproduce the flux of a
/// *rotated problem* — i.e. rotating the states, taking the x-flux, and rotating
/// the answer back must agree with taking the normal flux directly.
#[test]
fn rotated_flux_agrees_with_the_directional_scheme_on_grid_axes() {
    use field_efvm_riemann::{Hllc, RiemannFlux};
    use crate::RotatedFlux;

    let eos = IdealGas::air();
    let l = eos.prim_to_cons(&PrimVar::new(1.0, 300.0, -40.0, 0.0, 1.0e5, 348.3));
    let r = eos.prim_to_cons(&PrimVar::new(0.4, 600.0, 10.0, 0.0, 3.0e4, 261.2));
    let w = RotatedFlux(Hllc);
    for (n, _dir) in [([1.0, 0.0, 0.0], 0usize), ([-1.0, 0.0, 0.0], 0), ([0.0, 1.0, 0.0], 1), ([0.0, -1.0, 0.0], 1)] {
        let a = w.flux_normal(&l, &r, &eos, n);
        let b = Hllc.flux_normal(&l, &r, &eos, n);
        for (x, y) in [
            (a.rho, b.rho),
            (a.rho_u, b.rho_u),
            (a.rho_v, b.rho_v),
            (a.rho_w, b.rho_w),
            (a.rho_e, b.rho_e),
        ] {
            assert_eq!(x, y, "axis-aligned normal {n:?} must take the unwrapped path exactly");
        }
    }
}

#[test]
fn rotated_flux_is_rotationally_invariant() {
    use field_efvm_riemann::{Hllc, RiemannFlux};
    use crate::RotatedFlux;

    let eos = IdealGas::air();
    let w = RotatedFlux(Hllc);
    let theta = 20.0_f64.to_radians();
    // The sheared cone grid's radial-face normal.
    let n = [-theta.sin(), theta.cos(), 0.0];
    let l = eos.prim_to_cons(&PrimVar::new(1.0, 300.0, -40.0, 0.0, 1.0e5, 348.3));
    let r = eos.prim_to_cons(&PrimVar::new(0.4, 600.0, 10.0, 0.0, 3.0e4, 261.2));
    let got = w.flux_normal(&l, &r, &eos, n);

    // Independent construction: rotate the whole problem so the normal is +x,
    // take the x-direction flux, rotate the momentum flux back.
    let rot = |u: &ConsVar, s: f64| -> ConsVar {
        // Rotate by -theta_n about the azimuthal axis, where theta_n = atan2(n_y, n_x).
        let (ca, sa) = (n[0], n[1]); // n is a unit vector: (cos, sin) of its angle
        ConsVar::new(
            u.rho,
            s * (ca * u.rho_u + sa * u.rho_v),
            s * (-sa * u.rho_u + ca * u.rho_v),
            u.rho_w,
            u.rho_e,
        )
    };
    let fx = Hllc.flux(&rot(&l, 1.0), &rot(&r, 1.0), &eos, 0);
    let (ca, sa) = (n[0], n[1]);
    let want = ConsVar::new(
        fx.rho,
        ca * fx.rho_u - sa * fx.rho_v,
        sa * fx.rho_u + ca * fx.rho_v,
        fx.rho_w,
        fx.rho_e,
    );
    for (name, x, y) in [
        ("rho", got.rho, want.rho),
        ("rho_u", got.rho_u, want.rho_u),
        ("rho_v", got.rho_v, want.rho_v),
        ("rho_w", got.rho_w, want.rho_w),
        ("rho_e", got.rho_e, want.rho_e),
    ] {
        let s = want.rho_e.abs().max(1.0);
        assert!((x - y).abs() <= 1e-10 * s, "{name}: {x} vs {y}");
    }
}

/// A uniform state's normal flux through a rotated face must be the exact
/// physical Euler flux — no numerical dissipation can act when both sides agree.
/// This is what makes the free-stream gate exact on the sheared grid.
#[test]
fn rotated_flux_of_a_uniform_state_is_the_exact_physical_flux() {
    use field_efvm_riemann::{Hllc, RiemannFlux};
    use crate::RotatedFlux;

    let eos = IdealGas::air();
    let w = RotatedFlux(Hllc);
    let p = 5.0e4;
    let u = eos.prim_to_cons(&PrimVar::new(0.8, 900.0, 0.0, 0.0, p, p / (0.8 * 287.058)));
    let theta = 30.0_f64.to_radians();
    let n = [-theta.sin(), theta.cos(), 0.0];
    let got = w.flux_normal(&u, &u, &eos, n);
    let un = 900.0 * n[0];
    let want = ConsVar::new(
        u.rho * un,
        u.rho_u * un + p * n[0],
        u.rho_v * un + p * n[1],
        u.rho_w * un + p * n[2],
        (u.rho_e + p) * un,
    );
    for (name, x, y) in [
        ("rho", got.rho, want.rho),
        ("rho_u", got.rho_u, want.rho_u),
        ("rho_v", got.rho_v, want.rho_v),
        ("rho_w", got.rho_w, want.rho_w),
        ("rho_e", got.rho_e, want.rho_e),
    ] {
        let s = want.rho_e.abs().max(1.0);
        assert!((x - y).abs() <= 1e-9 * s, "{name}: {x} vs {y}");
    }
}

/// Radially stretched (y_edges) unsheared AxisymmetricMesh must preserve a
/// uniform axial free-stream to round-off, including on the r = 0 axis row.
#[test]
fn stretched_radial_y_edges_preserves_freestream_to_roundoff() {
    use field_efvm_riemann::RiemannFlux;
    use field_efvm_state::CfdState;

    let cfg = UniformMeshConfig {
        nx: 6,
        ny: 6,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.6, 1.0, 0.1],
        x_edges: None,
        y_edges: Some(vec![0.0, 0.05, 0.12, 0.25, 0.45, 0.70, 1.0]),
        z_edges: None,
    };
    let mesh = AxisymmetricMesh::new(&cfg, 0.0);
    let eos = IdealGas::air();
    let u0 = eos.prim_to_cons(&PrimVar::new(1.2, 180.0, 0.0, 0.0, 101_325.0, 294.2));
    let n = mesh.n_cells_total();

    let mut state = CfdState { u: vec![u0; n], rhs: vec![ConsVar::ZERO; n], u0: vec![u0; n] };
    // Inviscid face sum + hoop-pressure source must cancel to round-off in every cell.
    let flux = crate::RotatedFlux(field_efvm_riemann::Hllc);
    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let fl = flux.flux_normal(&state.u[f.owner], &state.u[f.other], &eos, nhat);
        let vo = mesh.cell_volume(f.owner);
        state.rhs[f.owner] -= fl * (area / vo);
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            let vn = mesh.cell_volume(f.other);
            state.rhs[f.other] += fl * (area / vn);
        }
    });
    for c in 0..n {
        if mesh.is_local_cell(c) {
            state.rhs[c].rho_v += eos.pressure(&state.u[c]) / mesh.cell_radius(c);
        }
    }
    for j in 0..6 {
        for i in 0..6 {
            let c = mesh.idx(i, j, 0);
            let r = state.rhs[c];
            assert!(r.rho.abs() < 1e-10, "({i},{j}) rho drift={}", r.rho);
            assert!(r.rho_u.abs() < 1e-8, "({i},{j}) rho_u drift={}", r.rho_u);
            assert!(r.rho_v.abs() < 1e-8, "({i},{j}) rho_v drift={}", r.rho_v);
            assert!(r.rho_e.abs() < 1e-5, "({i},{j}) rho_e drift={}", r.rho_e);
        }
    }
}

/// Runs the axisymmetric CFL system once on a uniform state with one cell replaced.
fn cfl_step_with(bad: ConsVar, fixed_dt: Option<f64>) -> f64 {
    use field_core::{register_field_data, FieldRegistry, FieldRegistryPlugin, MeshScheduleSet};
    use field_efvm_solver::{SolverConfig, SolverState};
    use field_efvm_state::CfdState;
    use grass_app::prelude::*;
    use grass_mpi::{CommResource, SingleProcessComm};

    let mesh = AxisymmetricMesh::new(&cfg(4, 4), 0.0);
    let (n, cell) = (mesh.n_cells_total(), mesh.idx(2, 1, 0));
    let gas = IdealGas::air();
    let mut u = vec![gas.prim_to_cons(&PrimVar::new(1.0, 50.0, 0.0, 0.0, 1.0e5, 0.0)); n];
    u[cell] = bad;

    let mut app = App::new();
    app.add_plugins(FieldRegistryPlugin);
    register_field_data!(
        app,
        CfdState { u, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] }
    );
    app.add_resource(mesh);
    app.add_resource(field_efvm_eos::EosResource(std::sync::Arc::new(gas)));
    app.add_resource(SolverConfig { fixed_dt, ..SolverConfig::default() });
    app.add_resource(SolverState::default());
    app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    app.add_resource(crate::AxisymCflTransport::default());
    app.add_update_system(crate::cfl_axisym_system::<AxisymmetricMesh>, MeshScheduleSet::Setup);
    app.prepare();
    assert_eq!(app.get_resource_ref::<FieldRegistry>().unwrap().expect::<CfdState>("u").u.len(), n);
    app.run();
    let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
    dt
}

#[test]
fn cfl_step_is_finite_on_a_physical_state() {
    let u = IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 50.0, 0.0, 0.0, 1.0e5, 0.0));
    let dt = cfl_step_with(u, None);
    assert!(dt.is_finite() && dt > 0.0, "dt = {dt}");
    assert_eq!(cfl_step_with(u, Some(1.0e-6)), 1.0e-6);
}

#[test]
#[should_panic(expected = "CFL time step")]
fn cfl_step_rejects_a_non_finite_cell() {
    cfl_step_with(ConsVar::new(1.0, 50.0, 0.0, 0.0, f64::NAN), None);
}

#[test]
#[should_panic(expected = "CFL time step")]
fn a_fixed_step_rejects_a_non_finite_cell() {
    cfl_step_with(ConsVar::new(1.0, 50.0, 0.0, 0.0, f64::NAN), Some(1.0e-6));
}

/// Runs a Mach 20 stream onto a dense blob on the axis with the reconstruction
/// `recon`; returns the step of the first unusable state.
fn first_unusable_step(recon: field_efvm_solver::ReconstructionConfig) -> Option<u64> {
    use crate::{AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMeshPlugin, AxisymmetricSolverPlugin};
    use field_core::FieldRegistryPlugin;
    use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicOutflow};
    use field_efvm_solver::{
        record_unusable_states, unusable_state, IdealGasPlugin, IntegratorPlugin, SlopeLimiter, SolverConfig,
    };
    use grass_app::prelude::*;
    use grass_mpi::{CommResource, SingleProcessComm};

    struct OneProcess;
    impl Plugin for OneProcess {
        fn build(&self, app: &mut App) {
            app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        }
        fn provides(&self) -> Vec<&str> {
            vec!["comm"]
        }
    }

    let gas = IdealGas::air();
    let start = move |x: [f64; 3]| {
        let blob = (x[0] - 0.6).hypot(x[1]) < 0.2;
        let (rho, u) = if blob { (20.0, 0.0) } else { (1.0, 7000.0) };
        gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, 1.0e5, 0.0))
    };
    let sides = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall);
    let mut app = App::new();
    app.add_plugins(OneProcess)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(cfg(32, 32)))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(start))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(sides))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(
            AxisymFluxPlugin::<AxisymmetricMesh>::hllc()
                .with_muscl(SlopeLimiter::MonotonizedCentral)
                .with_reconstruction(recon),
        )
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
    record_unusable_states(&mut app);
    app.prepare();
    for _ in 0..3 * 100 {
        app.run();
    }
    unusable_state(&app).map(|bad| bad.step)
}

#[test]
fn the_default_second_order_flux_survives_a_strong_shock() {
    use field_efvm_solver::ReconstructionConfig;
    assert!(first_unusable_step(ReconstructionConfig::unlimited()).is_some(), "the case tests nothing");
    assert_eq!(first_unusable_step(ReconstructionConfig::default()), None);
}

struct OneProcess;
impl grass_app::Plugin for OneProcess {
    fn build(&self, app: &mut grass_app::App) {
        app.add_resource(grass_mpi::CommResource(Box::new(grass_mpi::SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

/// A uniform flow along the axis stays uniform behind an axial total-state inflow, and every face fits.
#[test]
fn a_uniform_axial_flow_passes_a_total_state_inflow() {
    use crate::{
        AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMeshPlugin,
        AxisymmetricSolverPlugin,
    };
    use field_core::FieldRegistryPlugin;
    use field_efvm_boundary::{
        BoundaryPlugin, BoundaryRegistry, PressureOutlet, SlipWall, TotalStateInflow,
    };
    use field_efvm_solver::{IdealGasPlugin, IntegratorPlugin, SolverConfig};
    use field_efvm_state::InflowMisfits;
    use grass_app::prelude::*;

    let gas = IdealGas::air();
    let (p, t, mach) = (1e5, 300.0, 0.3);
    let u = mach * (gas.gamma * gas.r_gas * t).sqrt();
    let uniform = gas.prim_to_cons(&PrimVar::new(p / (gas.r_gas * t), u, 0.0, 0.0, p, t));
    let factor: f64 = 1.0 + 0.2 * mach * mach;
    let inflow = TotalStateInflow::new(p * factor.powf(3.5), t * factor, [1.0, 0.0, 0.0]);
    let sides = BoundaryRegistry::default()
        .with(BoundarySide::XLo, inflow)
        .with(BoundarySide::XHi, PressureOutlet { p })
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SlipWall)
        .with_axis(2, SlipWall);
    let mut app = App::new();
    app.add_plugins(OneProcess)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(cfg(16, 16)))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| uniform))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(sides))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();
    for _ in 0..3 * 200 {
        app.run();
    }
    assert_eq!(app.get_resource_ref::<InflowMisfits>().unwrap().last_step, None);
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<field_core::FieldRegistry>().unwrap();
    let state = reg.expect::<field_efvm_state::CfdState>("CfdState");
    for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
        let now = state.u[c];
        assert!((now.rho / uniform.rho - 1.0).abs() < 1e-10, "{now:?}");
        assert!((now.rho_u / uniform.rho_u - 1.0).abs() < 1e-10, "{now:?}");
        assert!(now.rho_v.abs() < 1e-10 * uniform.rho_u, "{now:?}");
    }
}

/// The normal of a sheared side is not along an axis, which the total-state inflow needs.
#[test]
#[should_panic(expected = "needs a side along an axis")]
fn a_sheared_side_refuses_a_total_state_inflow() {
    use crate::{AxisymStatePlugin, AxisymmetricMeshPlugin};
    use field_core::FieldRegistryPlugin;
    use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, TotalStateInflow};
    use field_efvm_solver::IdealGasPlugin;
    use grass_app::prelude::*;

    let still = IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1e5, 348.3));
    let inflow = TotalStateInflow::new(1.1e5, 350.0, [0.0, 1.0, 0.0]);
    let mut app = App::new();
    app.add_plugins(OneProcess)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::cone(cfg(4, 4), 0.2))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| still))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(
            BoundaryRegistry::default().with(BoundarySide::YLo, inflow),
        ));
    app.prepare();
    app.run();
}
