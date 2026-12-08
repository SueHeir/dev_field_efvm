//! [`RotatedFlux`] — a true normal-frame wrapper around any directional Riemann
//! solver, so faces whose normals are not grid axes get the right flux.
//!
//! `field_efvm_riemann::RiemannFlux::flux_normal`'s default implementation recovers an
//! axis and a sign from the face normal and calls the direction-indexed
//! `flux`. That is exact (and bit-for-bit the fused structured sweep) on a
//! Cartesian mesh, and its `debug_assert` says so: it refuses a normal with more
//! than one non-zero component. The sheared r–z grid used for the Taylor–Maccoll
//! cone has exactly such faces — the logical `y = const` faces have physical
//! normal `(−sin θ_c, cos θ_c, 0)` — so it needs the override the trait's own
//! documentation anticipates ("rotate momentum into the face frame, solve 1-D,
//! rotate back").
//!
//! This is legitimate because the Euler equations are **rotationally
//! invariant**: for any orthonormal frame `(n̂, t̂₁, t̂₂)`,
//! `F(U)·n̂ = R⁻¹ F₁(R U)`, where `R` rotates the momentum vector into that frame
//! and `F₁` is the flux in the first coordinate direction. So one directional
//! solve in the face frame *is* the normal flux; no new numerics are introduced
//! and the underlying scheme's wave-speed estimates and entropy properties are
//! unchanged.
//!
//! The tangential frame is chosen as `t̂₁ = (−n_r, n_z, 0)`, `t̂₂ = ẑ_azimuthal`,
//! which is the identity rotation when `n̂ = +x̂` — so an axial face goes through
//! bit-for-bit the same arithmetic as the unwrapped scheme. A radial face does
//! not (it permutes and negates components before the solve), which is why the
//! equivalence is a tested property rather than an assumed one; see the tests in
//! [`crate::tests`].

use field_efvm_eos::Eos;
use field_efvm_riemann::RiemannFlux;
use field_efvm_state::ConsVar;

/// Wraps a directional Riemann solver into a normal-frame one.
pub struct RotatedFlux<F>(pub F);

impl<F: RiemannFlux> RotatedFlux<F> {
    /// The wrapped scheme.
    pub fn inner(&self) -> &F {
        &self.0
    }
}

/// Rotate a conserved state's momentum into the frame `(n, t1, t2)`.
#[inline]
fn to_frame(u: &ConsVar, n: [f64; 3], t1: [f64; 3], t2: [f64; 3]) -> ConsVar {
    let m = [u.rho_u, u.rho_v, u.rho_w];
    ConsVar::new(
        u.rho,
        m[0] * n[0] + m[1] * n[1] + m[2] * n[2],
        m[0] * t1[0] + m[1] * t1[1] + m[2] * t1[2],
        m[0] * t2[0] + m[1] * t2[1] + m[2] * t2[2],
        u.rho_e,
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
        // Fast exact path: an axis-aligned normal needs no rotation, and taking
        // it keeps every Cartesian face bit-for-bit identical to the unwrapped
        // scheme (so wrapping a solver can never perturb an existing gate).
        let (a, b, c) = (normal[0].abs(), normal[1].abs(), normal[2].abs());
        let max = a.max(b).max(c);
        if max > 0.0 && (a + b + c - max) <= 1e-14 * max {
            return self.0.flux_normal(owner, other, eos, normal);
        }
        let n = normal;
        let t1 = [-n[1], n[0], 0.0];
        let t1m = (t1[0] * t1[0] + t1[1] * t1[1]).sqrt();
        // A purely azimuthal normal cannot occur in an axisymmetric mesh (those
        // faces are reported with zero area and never reach a flux call).
        debug_assert!(t1m > 0.0, "RotatedFlux: normal is purely azimuthal: {n:?}");
        let t1 = [t1[0] / t1m, t1[1] / t1m, 0.0];
        let t2 = [0.0, 0.0, 1.0];

        let ul = to_frame(owner, n, t1, t2);
        let ur = to_frame(other, n, t1, t2);
        let f = self.0.flux(&ul, &ur, eos, 0);
        // Rotate the momentum flux back: F_m = f_n n̂ + f_t1 t̂₁ + f_t2 t̂₂.
        ConsVar::new(
            f.rho,
            f.rho_u * n[0] + f.rho_v * t1[0] + f.rho_w * t2[0],
            f.rho_u * n[1] + f.rho_v * t1[1] + f.rho_w * t2[1],
            f.rho_u * n[2] + f.rho_v * t1[2] + f.rho_w * t2[2],
            f.rho_e,
        )
    }

    fn name(&self) -> &'static str {
        self.0.name()
    }
}
