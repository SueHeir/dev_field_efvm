//! Boundary conditions that an r–z run needs and a Cartesian one does not: the
//! **axis** condition at `r = 0`, and a slip wall whose normal is not a grid
//! axis (the sheared cone surface).

use field_efvm_boundary::BoundaryCondition;
use field_efvm_eos::Eos;
use field_efvm_state::ConsVar;
use field_core::{BoundarySide, Vec3};

/// The symmetry axis `r = 0`.
///
/// Reflects **both** the radial and the azimuthal momentum and copies density
/// and total energy. Reflecting `ρu_r` is the symmetry statement; reflecting
/// `ρu_θ` as well is what keeps a non-swirling run exactly non-swirling, and it
/// is the correct mirror for a swirling one too (`u_θ(−r) = −u_θ(r)`).
///
/// # This is not load-bearing for the flux, and that is the point
///
/// The face on the axis has radius zero, hence **area exactly zero**, so no flux
/// crosses it however the ghost is filled: axisymmetric conservation on the axis
/// comes from the metric, not from the boundary condition. What the ghost *is*
/// load-bearing for is the reconstruction and the wide stencils — a MUSCL slope
/// in the radial direction at the first interior row reads this ghost, and an
/// extrapolating (zero-gradient) ghost there would reconstruct a non-zero `u_r`
/// through the axis and put a spurious jet on the centreline. `Symmetry` from
/// `field_efvm_boundary` gives the same `ρu_r` flip for a `y`-side face; this type
/// exists so that the intent is named at the call site, so that `ρu_θ` is
/// handled, and so a single `with(YLo, AxisSymmetry)` reads as "this side is the
/// axis" in every r–z example.
pub struct AxisSymmetry;

impl BoundaryCondition for AxisSymmetry {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        debug_assert_eq!(
            side,
            BoundarySide::YLo,
            "AxisSymmetry belongs on the r = 0 side, which in field_efvm_axisym's convention \
             (logical y = r) is YLo",
        );
        let mut g = *interior;
        g.rho_v = -g.rho_v;
        g.rho_w = -g.rho_w;
        g
    }
    fn name(&self) -> &'static str {
        "AxisSymmetry"
    }
}

/// Inviscid slip wall with an arbitrary (not grid-aligned) outward normal.
///
/// Mirrors the momentum vector about the wall plane, `m' = m − 2 (m·n̂) n̂`, so the
/// wall-interpolated normal velocity is zero while the tangential component is
/// preserved. `field_efvm_boundary::SlipWall` is the special case `n̂ = ê_axis`; it
/// cannot express the surface of a sheared grid, where the wall is the logical
/// `y = 0` line but its physical normal is `(−shear, 1, 0)/√(1+shear²)`.
///
/// The normal is normalised on construction.
pub struct SlipWallOriented {
    n: Vec3,
}

impl SlipWallOriented {
    /// From any non-zero outward normal (it need not be a unit vector).
    pub fn new(normal: Vec3) -> Self {
        let m = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
        assert!(m > 0.0, "SlipWallOriented: normal must be non-zero");
        Self { n: [normal[0] / m, normal[1] / m, normal[2] / m] }
    }

    /// The outward normal of the surface of a cone of half-angle `theta`
    /// (radians) whose apex is at the origin and whose axis is `+z`, expressed in
    /// the **logical** frame of an [`crate::AxisymmetricMesh`] built with
    /// `shear = tan(theta)`.
    ///
    /// The surface is the logical line `y = 0`; its physical normal pointing away
    /// from the cone (into the fluid, i.e. toward larger `r`) is
    /// `(−sin θ, cos θ, 0)`. The ghost cell lies *inside* the body, so the
    /// outward normal of the fluid domain on that side is the negative of that —
    /// but the reflection `m − 2(m·n̂)n̂` is even in `n̂`, so either sign gives the
    /// same ghost. The physical-frame vector is what must be used, because the
    /// conserved momentum components are physical.
    pub fn cone_surface(theta: f64) -> Self {
        Self::new([-theta.sin(), theta.cos(), 0.0])
    }

    /// The unit outward normal in use.
    pub fn normal(&self) -> Vec3 {
        self.n
    }
}

impl BoundaryCondition for SlipWallOriented {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        let n = self.n;
        let m = [interior.rho_u, interior.rho_v, interior.rho_w];
        let mn = m[0] * n[0] + m[1] * n[1] + m[2] * n[2];
        let mut g = *interior;
        g.rho_u = m[0] - 2.0 * mn * n[0];
        g.rho_v = m[1] - 2.0 * mn * n[1];
        g.rho_w = m[2] - 2.0 * mn * n[2];
        g
    }
    fn name(&self) -> &'static str {
        "SlipWallOriented"
    }
}
