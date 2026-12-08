//! [`AxisymmetricMesh`] — a cylindrical (r–z) **metric** view of a logical
//! Cartesian grid, and the [`AxisymmetricMetrics`] trait that exposes a cell's
//! radius to physics.
//!
//! # What is axisymmetric about it
//!
//! Nothing in the *topology*. An axisymmetric finite-volume solver is an
//! ordinary 2-D structured solver in which only two numbers change:
//!
//! * a cell's control volume is `2π r_c · ΔA`, not `ΔA · Δθ-thickness`, and
//! * a face's area is `2π r_f · L_f`, not `L_f · thickness`,
//!
//! where `r_c` / `r_f` are the **centroid radii** of the cell / face and `ΔA`,
//! `L_f` are the plane measures of the logical cell and face. Both are *mesh
//! metrics*: they say how much volume and how much area a mesh entity has, which
//! is exactly what [`FvMesh::cell_volume`] and [`field_core::Face::area_normal`]
//! mean. No equation of state, flux, limiter or boundary condition appears here.
//!
//! The physics half of the r–z formulation — the hoop-pressure source term
//! `+p/r` on the radial momentum, and the axis boundary condition — lives in
//! [`crate::source`] and [`crate::axis_bc`], because those *are* CFD.
//!
//! # Why the metrics are exact, not approximate
//!
//! For a rectangle in the `(z, r)` plane spanning `r ∈ [r_lo, r_hi]`:
//!
//! ```text
//! V = π (r_hi² − r_lo²) Δz = 2π · (r_lo+r_hi)/2 · Δr Δz = 2π r_centroid · ΔA
//! ```
//!
//! and likewise `∫ dA = 2π r_centroid · L` along any straight face, because `r`
//! is a *linear* function of position and the integral of a linear function over
//! a convex region is its centroid value times the measure. So the "`2π r̄`"
//! rule is **exact** for any straight-sided cell at any orientation, not a
//! midpoint approximation. That is what lets the free-stream gate below hold to
//! round-off rather than to `O(Δr²)`.
//!
//! # The shear, and why it is here
//!
//! `shear = dr/dz` maps a logical Cartesian grid onto a **parallelogram** in the
//! `(z, r)` plane: physical `(z, r) = (x, y + shear·x)`. With `shear = 0` this is
//! the plain r–z grid. With `shear = tan θ_c` the logical line `y = 0` *is* the
//! surface of a cone of half-angle `θ_c` whose apex sits at the origin — so a
//! cone becomes a **body-fitted grid-aligned wall**, not a staircased immersed
//! boundary. That is what makes a clean grid-convergence ladder against the
//! Taylor–Maccoll solution possible (see `examples/bench_axisymmetric`).
//!
//! The price is that the logical axes are no longer orthogonal in physical space.
//! This wrapper pays it in exactly one place: the faces it reports carry
//! **physical** `area_normal` (so the Riemann flux and the momentum components it
//! produces are in the physical `(z, r, θ)` frame, as the conserved state is),
//! while `cell_centroid` and `Face::centroid` are reported in **logical**
//! coordinates, so that the existing MUSCL half-cell extrapolation
//! (`reconstruct_to_face`, which infers a `±0.5` offset per *axis* by comparing
//! centroids) stays a logical half-cell offset and remains correct under shear.
//! Use [`AxisymmetricMesh::physical_point`] to convert when you need physical
//! coordinates — an initial condition, a probe, an output writer.
//!
//! # Scope
//!
//! * Serial only. [`AxisymmetricMeshPlugin`] refuses to run on more than one
//!   rank rather than silently decomposing a mesh whose metrics it has not
//!   verified under partition. An r–z grid is ~100× cheaper than the 3-D quarter
//!   domain it replaces, which is the entire point, so single-rank is not the
//!   constraint it would be in 3-D.
//! * `nz == 1` is required: the third logical axis is the azimuthal direction,
//!   which an axisymmetric formulation integrates out. Its faces are reported
//!   with zero area so the flux loop skips them while the boundary system still
//!   fills their ghosts.
//! * Uniform spacing only (`y_edges` / `z_edges` must be `None`). Radial
//!   stretching is a natural extension — the `2π r̄` rule does not care — but it
//!   is not verified here, so it is rejected rather than assumed.

use field_core::{
    CartesianMesh, Face, FvMesh, HaloPlan, StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};

/// A mesh that can report the **cylindrical radius** of a cell centroid.
///
/// This is the one piece of geometry an axisymmetric *physics* term needs: the
/// hoop-pressure source is `p/r`, and a conduction or material-response tier's
/// cylindrical source terms (`(1/r) ∂(r q_r)/∂r` written as a divergence plus a
/// `q_r/r` correction) need the same number. Keeping it a trait rather than a
/// concrete type means such a tier can supply its own mesh and reuse
/// [`crate::source::hoop_pressure_system`]-shaped systems unchanged.
pub trait AxisymmetricMetrics: FvMesh {
    /// Cylindrical radius of cell `c`'s centroid, in physical length units.
    ///
    /// For a ghost cell mirrored across the axis this is **negative**; callers
    /// that only touch owned cells (the hoop source, the CFL) never see one.
    fn cell_radius(&self, c: usize) -> f64;

    /// Physical `(z, r, θ-dummy)` position of the *logical* point `p`.
    fn physical_point(&self, p: Vec3) -> Vec3;
}

/// Cylindrical (r–z) metrics over a logical Cartesian [`UniformMesh`].
///
/// Axis convention: logical `x` is the **axial** coordinate `z`, logical `y` is
/// the **radial** coordinate `r`, and logical `z` is the degenerate azimuthal
/// direction (`nz == 1`). Conserved momentum components `(ρu, ρv, ρw)` are
/// therefore `(ρu_z, ρu_r, ρu_θ)`.
pub struct AxisymmetricMesh {
    inner: UniformMesh,
    /// `dr/dz` of the logical `y = const` lines. `0` for a plain r–z grid.
    shear: f64,
    /// Logical cell thickness along the degenerate third axis, divided out of
    /// `UniformMesh::cell_volume` to recover the plane measure `ΔA`.
    inv_dz_logical: f64,
}

const TWO_PI: f64 = std::f64::consts::TAU;
const EMPTY: &[usize] = &[];

impl AxisymmetricMesh {
    /// Build from a logical grid configuration and a shear `dr/dz`.
    ///
    /// # Panics
    ///
    /// If `cfg.nz != 1`, or if either stretching array is set (see the module
    /// docs on scope), or if `cfg.bounds_lo[1]` would place a *local* cell at a
    /// non-positive radius when `shear == 0` — i.e. a plain r–z grid whose first
    /// interior row is not the axis row and not strictly outside it.
    pub fn new(cfg: &UniformMeshConfig, shear: f64) -> Self {
        assert_eq!(
            cfg.nz, 1,
            "AxisymmetricMesh: the third logical axis is azimuthal and must have nz == 1 \
             (an axisymmetric formulation integrates it out)",
        );
        assert!(
            cfg.z_edges.is_none(),
            "AxisymmetricMesh: azimuthal stretching is not supported; pass z_edges = None",
        );
        assert!(
            shear == 0.0 || cfg.y_edges.is_none(),
            "AxisymmetricMesh: radial stretching (y_edges) is only supported for unsheared r-z grids (shear == 0)",
        );
        assert!(
            cfg.bounds_lo[1] >= 0.0,
            "AxisymmetricMesh: the radial lower bound must be >= 0 (r = 0 is the axis), got {}",
            cfg.bounds_lo[1],
        );
        assert!(shear.is_finite(), "AxisymmetricMesh: shear must be finite");
        let inner = UniformMesh::from_config(cfg);
        let dz = inner.spacing(2, 0);
        Self { inner, shear, inv_dz_logical: 1.0 / dz }
    }

    /// The logical Cartesian mesh underneath. Exposed so an example can use
    /// `idx` / `idx_raw` / `dims` without re-deriving them.
    pub fn logical(&self) -> &UniformMesh {
        &self.inner
    }

    /// `dr/dz` of the logical `y = const` lines.
    pub fn shear(&self) -> f64 {
        self.shear
    }

    /// Plane (2-D) measure `ΔA = Δx·Δy` of cell `c`. Shear preserves area, so
    /// this is the logical cell area.
    #[inline]
    fn plane_area(&self, c: usize) -> f64 {
        self.inner.cell_volume(c) * self.inv_dz_logical
    }

    /// Outward physical unit normal of a logical `y = const` face, times the
    /// factor that converts a logical `Δx` into the slanted face's true length.
    /// Their product is `(−shear, 1, 0)`, which is why
    /// [`FvMesh::for_each_face`] below needs no `sqrt`.
    #[inline]
    fn radial_face_vector(&self) -> Vec3 {
        [-self.shear, 1.0, 0.0]
    }
}

impl AxisymmetricMetrics for AxisymmetricMesh {
    #[inline]
    fn cell_radius(&self, c: usize) -> f64 {
        let lc = self.inner.cell_centroid(c);
        lc[1] + self.shear * lc[0]
    }

    #[inline]
    fn physical_point(&self, p: Vec3) -> Vec3 {
        [p[0], p[1] + self.shear * p[0], p[2]]
    }
}

impl FvMesh for AxisymmetricMesh {
    fn n_local_cells(&self) -> usize {
        self.inner.n_local_cells()
    }

    fn n_cells_total(&self) -> usize {
        self.inner.n_cells_total()
    }

    fn is_local_cell(&self, c: usize) -> bool {
        self.inner.is_local_cell(c)
    }

    /// `2π |r_c| · ΔA`. Exact for a straight-sided cell (see the module docs).
    ///
    /// The absolute value matters only for the ghost row mirrored across the
    /// axis, whose centroid radius is negative: `|r|` makes its volume the
    /// mirror image of the first interior row's, which is what a reflected ghost
    /// should have. Owned cells always have `r_c > 0`.
    fn cell_volume(&self, c: usize) -> f64 {
        TWO_PI * self.cell_radius(c).abs() * self.plane_area(c)
    }

    /// **Logical** centroid, not physical — see the module docs on shear. Use
    /// [`AxisymmetricMetrics::physical_point`] on the result for the physical
    /// `(z, r)` position.
    fn cell_centroid(&self, c: usize) -> Vec3 {
        self.inner.cell_centroid(c)
    }

    /// The logical mesh's faces, re-measured with cylindrical areas and physical
    /// normals. Topology, ownership and `patch` assignment (and therefore the
    /// MPI-vs-physical-boundary distinction) are the logical mesh's, unchanged.
    fn for_each_face(&self, f: &mut dyn FnMut(&Face)) {
        let shear = self.shear;
        let rfv = self.radial_face_vector();
        self.inner.for_each_face(&mut |lf| {
            let an = lf.area_normal;
            // The logical mesh emits axis-aligned faces only; identify which axis
            // and which side from the single non-zero component.
            let (axis, sign, logical_area) = if an[0] != 0.0 {
                (0usize, an[0].signum(), an[0].abs())
            } else if an[1] != 0.0 {
                (1, an[1].signum(), an[1].abs())
            } else {
                (2, an[2].signum(), an[2].abs())
            };
            // Centroid radius of this face, from its logical centroid.
            let r_f = lf.centroid[1] + shear * lf.centroid[0];
            let area_normal: Vec3 = match axis {
                // Logical x = const ⇒ physical z = const. The face is the radial
                // segment at that z; its length is the logical Δy and its normal
                // is ±ẑ. logical_area = Δy·Δz_logical, so divide out Δz_logical.
                0 => [sign * TWO_PI * r_f * logical_area * self.inv_dz_logical, 0.0, 0.0],
                // Logical y = const ⇒ the slanted line r = y + shear·z. Its true
                // length is Δx·√(1+shear²) and its unit normal is
                // ±(−shear, 1, 0)/√(1+shear²); the roots cancel.
                1 => {
                    let s = sign * TWO_PI * r_f * logical_area * self.inv_dz_logical;
                    [s * rfv[0], s * rfv[1], 0.0]
                }
                // Azimuthal face: integrated out. Zero area ⇒ the flux loop skips
                // it (it tests `area == 0.0`), while `boundary_system` still fills
                // its ghost from the registered BC, keeping the wide viscous and
                // reconstruction stencils well defined.
                _ => [0.0, 0.0, 0.0],
            };
            f(&Face {
                owner: lf.owner,
                other: lf.other,
                area_normal,
                // Logical, to match `cell_centroid` — see the module docs.
                centroid: lf.centroid,
                patch: lf.patch,
            });
        });
    }

    fn halo_plan(&self) -> &HaloPlan {
        self.inner.halo_plan()
    }
}

impl StructuredMesh for AxisymmetricMesh {
    fn dims(&self) -> [usize; 3] {
        self.inner.dims()
    }
    fn n_ghost(&self) -> usize {
        self.inner.n_ghost()
    }
    fn total_dims(&self) -> [usize; 3] {
        self.inner.total_dims()
    }
    fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        self.inner.idx(i, j, k)
    }
    fn idx_raw(&self, ir: usize, jr: usize, kr: usize) -> usize {
        self.inner.idx_raw(ir, jr, kr)
    }
    /// **Logical** spacing. Under shear the logical axes are not orthogonal in
    /// physical space, so this is a stencil step, not a physical distance; the
    /// axisymmetric CFL ([`crate::source::cfl_axisym_system`]) therefore works
    /// from face areas and volumes instead of from spacings.
    fn spacing(&self, axis: usize, n: usize) -> f64 {
        self.inner.spacing(axis, n)
    }
    /// Locates a **logical** point. Callers holding a physical `(z, r)` must
    /// invert the shear first (`y = r − shear·z`).
    fn locate(&self, point: Vec3) -> Option<([usize; 3], [f64; 3])> {
        self.inner.locate(point)
    }
}

impl CartesianMesh for AxisymmetricMesh {
    /// Logical-axis neighbours, as the MUSCL slope pass wants them. The
    /// azimuthal axis has no neighbours: an axisymmetric field has no θ
    /// variation, so returning an empty slice makes that axis's slope
    /// identically zero instead of depending on what the azimuthal ghost holds.
    fn axis_neighbors(&self, c: usize, axis: usize, hi: bool) -> &[usize] {
        if axis == 2 {
            return EMPTY;
        }
        self.inner.axis_neighbors(c, axis, hi)
    }
}
