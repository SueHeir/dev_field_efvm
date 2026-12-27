//! Moving inflow patch (nozzle exit plane) attached to a prescribed-motion rigid
//! body immersed boundary.
//!
//! A nozzle exit patch is defined in **body-local coordinates** (`local_center`,
//! `local_normal`, `exit_radius`) and attached to a [`MovingRigidBody`](crate::moving_body::MovingRigidBody)
//! by `body_id`. As the body translates (and optionally rotates), the nozzle exit
//! plane moves rigidly with it, and solid ghost cells immediately behind the exit
//! plane are populated with the nozzle exit state (in the world frame,
//! `u_exit_world = v_nozzle_body + V_exit_rel * n_exit`) instead of the no-slip
//! wall mirror.
//!
//! Fluxes across fluid↔nozzle faces are then evaluated by the solver's own
//! Riemann flux scheme (HLLC, Rusanov, AUSM+-up), so sonic and supersonic
//! underexpanded jets, Prandtl-Meyer expansion fans, Mach diamonds, and ground
//! impingement are handled natively and conservatively.
//!
//! Two thermodynamic specifications are supported via [`NozzleStateSpec`]:
//! - [`NozzleStateSpec::ExitState`]: direct exit primitives `(rho, p, T, V_exit_rel)`.
//! - [`NozzleStateSpec::TotalConditions`]: chamber stagnation `(p0, T0)` and exit
//!   Mach number `M_exit >= 1.0`, expanded isentropically using the active
//!   [`IdealGas`] `(gamma, R)`.

use crate::moving_body::RigidPose;
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_state::{ConsVar, PrimVar};
use field_core::Vec3;

/// Exact 1-D overlap length of intervals `[a0, a1]` and `[b0, b1]`.
#[inline]
pub fn interval_overlap(a0: f64, a1: f64, b0: f64, b1: f64) -> f64 {
    let lo = a0.max(b0);
    let hi = a1.min(b1);
    (hi - lo).max(0.0)
}

/// Exact antiderivative of `sqrt(r^2 - x^2)` for `|x| <= r`:
/// `0.5 * (x * sqrt(r^2 - x^2) + r^2 * asin(x / r))`.
#[inline]
fn circle_arc_antideriv(r: f64, x: f64) -> f64 {
    let r2 = r * r;
    let rad = (r2 - x * x).max(0.0).sqrt();
    let ratio = (x / r).clamp(-1.0, 1.0);
    0.5 * (x * rad + r2 * ratio.asin())
}

/// Exact area of intersection of the first-quadrant quarter-disk
/// `{x >= 0, y >= 0, x^2 + y^2 <= r^2}` with rectangle `[p0, p1] × [q0, q1]`
/// where `0 <= p0 <= p1` and `0 <= q0 <= q1`.
#[inline]
fn quarter_circle_rect_area(r: f64, p0: f64, p1: f64, q0: f64, q1: f64) -> f64 {
    if p1 <= p0 || q1 <= q0 || r <= 0.0 {
        return 0.0;
    }
    let r2 = r * r;
    if p0 * p0 + q0 * q0 >= r2 {
        return 0.0;
    }
    if p1 * p1 + q1 * q1 <= r2 {
        return (p1 - p0) * (q1 - q0);
    }
    let x_hi = if q1 < r { (r2 - q1 * q1).max(0.0).sqrt() } else { 0.0 };
    let x_lo = if q0 < r { (r2 - q0 * q0).max(0.0).sqrt() } else { 0.0 };

    // 1. Full-height rectangular strip where circle lies above q1.
    let mut area = 0.0;
    let rect_hi = p1.min(x_hi);
    if rect_hi > p0 {
        area += (rect_hi - p0) * (q1 - q0);
    }

    // 2. Curved circular-arc strip where q0 <= sqrt(r^2 - x^2) <= q1.
    let s0 = p0.max(x_hi);
    let s1 = p1.min(x_lo);
    if s1 > s0 {
        area += (circle_arc_antideriv(r, s1) - circle_arc_antideriv(r, s0)) - q0 * (s1 - s0);
    }
    area.max(0.0)
}

/// Exact analytical area of intersection of a circle of `radius` centered at
/// `(cx, cy)` with an axis-aligned rectangle `[x0, x1] × [y0, y1]`.
///
/// Splits the shifted rectangle along the coordinate axes into at most four
/// first-quadrant sub-rectangles by reflection symmetry and integrates
/// `sqrt(R^2 - x^2)` analytically on each. Zero heap allocations; machine
/// precision (`~1e-15`) across all resolutions and sub-cell offsets.
#[inline]
pub fn circle_rect_intersection_area(
    cx: f64,
    cy: f64,
    radius: f64,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
) -> f64 {
    if radius <= 0.0 || x1 <= x0 || y1 <= y0 {
        return 0.0;
    }
    let a0 = x0 - cx;
    let a1 = x1 - cx;
    let b0 = y0 - cy;
    let b1 = y1 - cy;

    // Split [a0, a1] at 0 into up to 2 non-negative intervals.
    let mut x_segs = [(0.0_f64, 0.0_f64); 2];
    let mut nx = 0usize;
    if a0 < 0.0 {
        let p0 = (-a1).max(0.0);
        let p1 = -a0;
        if p1 > p0 {
            x_segs[nx] = (p0, p1);
            nx += 1;
        }
    }
    if a1 > 0.0 {
        let p0 = a0.max(0.0);
        let p1 = a1;
        if p1 > p0 {
            x_segs[nx] = (p0, p1);
            nx += 1;
        }
    }

    // Split [b0, b1] at 0 into up to 2 non-negative intervals.
    let mut y_segs = [(0.0_f64, 0.0_f64); 2];
    let mut ny = 0usize;
    if b0 < 0.0 {
        let q0 = (-b1).max(0.0);
        let q1 = -b0;
        if q1 > q0 {
            y_segs[ny] = (q0, q1);
            ny += 1;
        }
    }
    if b1 > 0.0 {
        let q0 = b0.max(0.0);
        let q1 = b1;
        if q1 > q0 {
            y_segs[ny] = (q0, q1);
            ny += 1;
        }
    }

    let mut total = 0.0;
    for &(p0, p1) in &x_segs[..nx] {
        for &(q0, q1) in &y_segs[..ny] {
            total += quarter_circle_rect_area(radius, p0, p1, q0, q1);
        }
    }
    total
}

/// Exact area fraction of an axisymmetric annular face spanning `[r_lo, r_hi]`
/// (`0 <= r_lo < r_hi`) covered by a circular nozzle of `exit_radius` centered
/// on the symmetry axis `r = 0`: `(r_ov_hi^2 - r_ov_lo^2) / (r_hi^2 - r_lo^2)`.
#[inline]
pub fn annulus_interval_area_fraction(r_lo: f64, r_hi: f64, exit_radius: f64) -> f64 {
    let lo = r_lo.max(0.0);
    let hi = r_hi.max(lo);
    let denom = hi * hi - lo * lo;
    if denom <= 0.0 || exit_radius <= lo {
        return 0.0;
    }
    let ov_hi = hi.min(exit_radius);
    ((ov_hi * ov_hi - lo * lo) / denom).clamp(0.0, 1.0)
}

/// Thermodynamic and kinematic specification of a nozzle exit plane.
#[derive(Debug, Clone, Copy)]
pub enum NozzleStateSpec {
    /// Directly prescribed static exit state and exhaust speed relative to the
    /// moving body along the nozzle outward normal.
    ExitState {
        /// Exit static density \[kg/m^3\] (must be > 0).
        rho: f64,
        /// Exit static pressure \[Pa\] (must be > 0).
        p: f64,
        /// Exit static temperature \[K\] (must be > 0).
        t: f64,
        /// Exhaust speed relative to the body along `local_normal` \[m/s\] (>= 0).
        exit_speed_rel: f64,
    },
    /// Prescribed chamber stagnation conditions `(p0, t0)` and exit Mach number
    /// `mach_exit` (typically `1.0` for a sonic throat or `> 1.0` for a supersonic
    /// underexpanded nozzle). Static exit state is computed from exact 1-D
    /// isentropic ideal-gas relations:
    ///
    /// ```text
    /// T_e   = T_0 / (1 + 0.5 * (gamma - 1) * M_e^2)
    /// p_e   = p_0 * (T_e / T_0)^(gamma / (gamma - 1))
    /// rho_e = p_e / (R * T_e)
    /// V_e   = M_e * sqrt(gamma * R * T_e)
    /// ```
    TotalConditions {
        /// Chamber stagnation pressure `p_0` \[Pa\] (must be > 0).
        p0: f64,
        /// Chamber stagnation temperature `T_0` \[K\] (must be > 0).
        t0: f64,
        /// Design exit Mach number `M_e` (must be > 0; `>= 1.0` for sonic/supersonic).
        mach_exit: f64,
    },
}

impl NozzleStateSpec {
    /// Evaluate the static exit primitives `(rho_e, p_e, T_e)` and relative
    /// exhaust speed `V_e_rel` \[m/s\] for the given ideal gas.
    pub fn evaluate(&self, gas: &IdealGas) -> (f64, f64, f64, f64) {
        match *self {
            Self::ExitState {
                rho,
                p,
                t,
                exit_speed_rel,
            } => {
                debug_assert!(rho > 0.0 && p > 0.0 && t > 0.0);
                (rho, p, t, exit_speed_rel)
            }
            Self::TotalConditions { p0, t0, mach_exit } => {
                debug_assert!(p0 > 0.0 && t0 > 0.0 && mach_exit > 0.0);
                let g = gas.gamma;
                let factor = 1.0 + 0.5 * (g - 1.0) * mach_exit * mach_exit;
                let t_e = t0 / factor;
                let p_e = p0 * (t_e / t0).powf(g / (g - 1.0));
                let rho_e = p_e / (gas.r_gas * t_e);
                let a_e = (g * gas.r_gas * t_e).sqrt();
                let v_rel = mach_exit * a_e;
                (rho_e, p_e, t_e, v_rel)
            }
        }
    }

    /// Analytic 1-D mass flow rate `mdot = rho_e * V_e_rel * area` \[kg/s\].
    pub fn analytic_mass_flow(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, _, _, v_rel) = self.evaluate(gas);
        rho_e * v_rel * exit_area
    }

    /// Analytic 1-D momentum thrust relative to the body `(rho_e * V_e_rel^2 + p_e) * area` \[N\].
    pub fn analytic_gross_thrust(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, p_e, _, v_rel) = self.evaluate(gas);
        (rho_e * v_rel * v_rel + p_e) * exit_area
    }

    /// Analytic 1-D total enthalpy flux relative to the body `mdot * h0` \[W\].
    pub fn analytic_energy_flux_rel(&self, gas: &IdealGas, exit_area: f64) -> f64 {
        let (rho_e, p_e, _, v_rel) = self.evaluate(gas);
        let rho_e_int = p_e / (gas.gamma - 1.0);
        let rho_e_tot = rho_e_int + 0.5 * rho_e * v_rel * v_rel;
        (rho_e_tot + p_e) * v_rel * exit_area
    }

    /// Exit `(rho, p, T)` and speed relative to the body with gas at `p_out` outside.
    ///
    /// Nothing outside reaches a supersonic exit, so it keeps its specified state. That holds
    /// up to [`Self::highest_outside_pressure`]; above it the result is not valid. An exit at
    /// or below Mach 1 keeps its total pressure and temperature and takes the outside
    /// pressure, down to the pressure at which it chokes. It stops when the outside pressure
    /// reaches the total one.
    pub fn evaluate_against(&self, gas: &IdealGas, p_out: f64) -> (f64, f64, f64, f64) {
        let (rho, p, t, speed) = self.evaluate(gas);
        let g = gas.gamma;
        let mach_squared = speed * speed / (g * gas.r_gas * t);
        if mach_squared > 1.0 + 1e-9 {
            return (rho, p, t, speed);
        }
        let factor = 1.0 + 0.5 * (g - 1.0) * mach_squared;
        let (p0, t0) = (p * factor.powf(g / (g - 1.0)), t * factor);
        let p_choked = p0 * (2.0 / (g + 1.0)).powf(g / (g - 1.0));
        let p_exit = p_out.max(p_choked);
        let t_exit = t0 * (p_exit / p0).min(1.0).powf((g - 1.0) / g);
        let speed = (2.0 * g / (g - 1.0) * gas.r_gas * (t0 - t_exit)).sqrt();
        (p_exit / (gas.r_gas * t_exit), p_exit, t_exit, speed)
    }

    /// Outside pressure at which a normal shock stands in a supersonic exit \[Pa\].
    ///
    /// Above it the shock moves into the nozzle and the exit is no longer supersonic. A real
    /// nozzle separates earlier. Infinite for an exit at or below Mach 1.
    pub fn highest_outside_pressure(&self, gas: &IdealGas) -> f64 {
        let (_, p, t, speed) = self.evaluate(gas);
        let g = gas.gamma;
        let mach_squared = speed * speed / (g * gas.r_gas * t);
        if mach_squared > 1.0 + 1e-9 {
            p * (1.0 + 2.0 * g / (g + 1.0) * (mach_squared - 1.0))
        } else {
            f64::INFINITY
        }
    }

    /// World-frame exit state for a nozzle that moves at `v_nozzle` and blows along `n_world`,
    /// with gas at `p_out` outside.
    pub fn world_cons_against(
        &self,
        gas: &IdealGas,
        eos: &dyn Eos,
        v_nozzle: Vec3,
        n_world: Vec3,
        p_out: f64,
    ) -> ConsVar {
        let (rho, p, t, speed) = self.evaluate_against(gas, p_out);
        let [u, v, w] = [0, 1, 2].map(|d| v_nozzle[d] + speed * n_world[d]);
        eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t))
    }

    /// World-frame specified exit state for a nozzle that moves at `v_nozzle` and blows along
    /// `n_world`.
    pub fn world_cons(&self, gas: &IdealGas, eos: &dyn Eos, v_nozzle: Vec3, n_world: Vec3) -> ConsVar {
        let (rho_e, p_e, t_e, v_rel) = self.evaluate(gas);
        let [u, v, w] = [0, 1, 2].map(|d| v_nozzle[d] + v_rel * n_world[d]);
        eos.prim_to_cons(&PrimVar::new(rho_e, u, v, w, p_e, t_e))
    }
}

/// A nozzle exit plane rigidly attached to a [`MovingRigidBody`](crate::moving_body::MovingRigidBody).
#[derive(Debug, Clone)]
pub struct MovingNozzle {
    /// Index (`id`) of the parent body in [`MovingBodies`](crate::moving_body::MovingBodies).
    pub body_id: u32,
    /// Center of the nozzle exit plane in body-local coordinates \[m\].
    pub local_center: Vec3,
    /// Unit outward exhaust direction in body-local coordinates (normalized on construction).
    pub local_normal: Vec3,
    /// Half-width (in 2-D) or radius (in 3-D) of the nozzle exit aperture \[m\].
    pub exit_radius: f64,
    /// Thermodynamic / exit-state specification.
    pub spec: NozzleStateSpec,
    /// Optional activation window `[t_start, t_end]` (always active if `None`).
    pub active_window: Option<(f64, f64)>,
    /// If `true`, treat the aperture as a 2-D slit in the xy-plane (ignoring z offset).
    pub is_2d: bool,
    /// If `true` (default), apply sub-cell area-preserving flux weighting on
    /// partially covered fluid↔solid nozzle faces so total exit area, mass flux,
    /// and momentum flux match the analytical aperture across coarse Cartesian
    /// grids and arbitrary sub-cell offsets. Setting `false` reverts to binary
    /// centroid staircasing (`r_perp <= exit_radius`).
    pub subcell_flux_weighting: bool,
}

impl MovingNozzle {
    /// Create a new moving nozzle attached to `body_id`.
    pub fn new(
        body_id: u32,
        local_center: Vec3,
        local_normal: Vec3,
        exit_radius: f64,
        spec: NozzleStateSpec,
    ) -> Self {
        let nlen = (local_normal[0] * local_normal[0]
            + local_normal[1] * local_normal[1]
            + local_normal[2] * local_normal[2])
            .sqrt();
        assert!(nlen > 1e-12, "MovingNozzle local_normal must be non-zero");
        assert!(exit_radius > 0.0, "MovingNozzle exit_radius must be positive");
        Self {
            body_id,
            local_center,
            local_normal: [
                local_normal[0] / nlen,
                local_normal[1] / nlen,
                local_normal[2] / nlen,
            ],
            exit_radius,
            spec,
            active_window: None,
            is_2d: true,
            subcell_flux_weighting: true,
        }
    }

    /// Mark this nozzle as a 3-D circular aperture (radial distance includes z).
    pub fn into_3d(mut self) -> Self {
        self.is_2d = false;
        self
    }

    /// Enable or disable sub-cell area-preserving flux weighting on partially
    /// covered nozzle faces (enabled by default).
    pub fn with_subcell_flux_weighting(mut self, enabled: bool) -> Self {
        self.subcell_flux_weighting = enabled;
        self
    }

    /// Exact analytical exit area \[m^2\]: `2 * exit_radius * depth_z` in 2-D
    /// slit mode, or `pi * exit_radius^2` in 3-D circular mode.
    #[inline]
    pub fn analytic_exit_area(&self, depth_z: f64) -> f64 {
        if self.is_2d {
            2.0 * self.exit_radius * depth_z
        } else {
            std::f64::consts::PI * self.exit_radius * self.exit_radius
        }
    }

    /// Restrict nozzle firing to `t_start <= t <= t_end`.
    pub fn with_active_window(mut self, t_start: f64, t_end: f64) -> Self {
        self.active_window = Some((t_start, t_end));
        self
    }

    /// Whether the nozzle is active at simulation time `t`.
    #[inline]
    pub fn is_active(&self, t: f64) -> bool {
        match self.active_window {
            Some((t0, t1)) => t >= t0 && t <= t1,
            None => true,
        }
    }

    /// World-frame center of the nozzle exit plane for the given parent `pose`.
    #[inline]
    pub fn world_center(&self, pose: &RigidPose) -> Vec3 {
        pose.local_to_world(self.local_center)
    }

    /// World-frame unit exhaust direction for the given parent `pose`.
    #[inline]
    pub fn world_normal(&self, pose: &RigidPose) -> Vec3 {
        pose.local_dir_to_world(self.local_normal)
    }

    /// World-frame rigid-body velocity of the nozzle exit center.
    #[inline]
    pub fn world_velocity(&self, pose: &RigidPose) -> Vec3 {
        pose.wall_velocity(self.world_center(pose))
    }

    /// Sub-cell area fraction `alpha in [0, 1]` of a Cartesian fluid↔solid face
    /// covered by this nozzle's exit aperture.
    ///
    /// - `face_centroid`: world-frame centroid of the fluid↔solid face.
    /// - `face_normal_sf`: outward unit normal pointing **from solid into fluid**.
    /// - `face_extents`: `[dx, dy, dz]` cell spacings of the face's adjacent cell.
    ///
    /// Counts at any distance from the exit plane: on a curved body the rim lies behind it.
    /// So a hollow body, with two forward faces on one line along the jet, would blow twice.
    ///
    /// When [`Self::subcell_flux_weighting`] is `true` and the face normal
    /// aligns with `world_normal(pose)` (`n_sf · n_e > 1 - 1e-9`):
    /// - In 3-D (`!is_2d`): computes the **exact analytical circle–rectangle
    ///   intersection area** via [`circle_rect_intersection_area`], conserving
    ///   `sum(alpha * A_face) = pi * R^2` to machine precision across any grid
    ///   resolution and sub-cell offset.
    /// - In 2-D (`is_2d`): computes the exact 1-D slit–face interval overlap
    ///   via [`interval_overlap`], conserving `sum(alpha * A_face) = 2 * R * dz`.
    ///
    /// For tilted nozzles (`1e-9 < n_sf · n_e <= 1 - 1e-9`), evaluates an 8-point
    /// (2-D) or 8×8-point (3-D) midpoint sub-cell quadrature over the face.
    /// When `subcell_flux_weighting` is `false`, returns `1.0` if the face
    /// centroid has `r_perp <= exit_radius` and `0.0` otherwise.
    #[inline]
    pub fn face_area_fraction(
        &self,
        pose: &RigidPose,
        face_centroid: Vec3,
        face_normal_sf: Vec3,
        face_extents: Vec3,
    ) -> f64 {
        let fn_len = (face_normal_sf[0] * face_normal_sf[0]
            + face_normal_sf[1] * face_normal_sf[1]
            + face_normal_sf[2] * face_normal_sf[2])
            .sqrt();
        if fn_len <= 1e-15 {
            return 0.0;
        }
        let n_sf = [
            face_normal_sf[0] / fn_len,
            face_normal_sf[1] / fn_len,
            face_normal_sf[2] / fn_len,
        ];
        let xe = self.world_center(pose);
        let ne = self.world_normal(pose);
        let align = n_sf[0] * ne[0] + n_sf[1] * ne[1] + n_sf[2] * ne[2];
        // Any face that points forward at all carries part of a tilted, stepped exit.
        if align <= 1e-9 {
            return 0.0;
        }

        let d = [
            face_centroid[0] - xe[0],
            face_centroid[1] - xe[1],
            if self.is_2d { 0.0 } else { face_centroid[2] - xe[2] },
        ];
        let s = d[0] * ne[0] + d[1] * ne[1] + d[2] * ne[2];

        if !self.subcell_flux_weighting {
            let tx = d[0] - s * ne[0];
            let ty = d[1] - s * ne[1];
            let tz = if self.is_2d { 0.0 } else { d[2] - s * ne[2] };
            let r_perp = (tx * tx + ty * ty + tz * tz).sqrt();
            return if r_perp <= self.exit_radius { 1.0 } else { 0.0 };
        }

        // Dominant Cartesian face axis and its two tangent axes (t0, t1).
        let (t0, t1) = if n_sf[0].abs() >= n_sf[1].abs() && n_sf[0].abs() >= n_sf[2].abs() {
            (1usize, 2usize)
        } else if n_sf[1].abs() >= n_sf[2].abs() {
            (0usize, 2usize)
        } else {
            (0usize, 1usize)
        };
        let du = face_extents[t0];
        let dv = face_extents[t1];
        if du <= 0.0 || (!self.is_2d && dv <= 0.0) {
            return 0.0;
        }
        let hu = 0.5 * du;
        let hv = 0.5 * dv;

        // Exact analytical intersection when the face lies in the nozzle exit plane.
        if align > 1.0 - 1e-9 {
            if self.is_2d {
                let u0 = face_centroid[t0] - hu;
                let u1 = face_centroid[t0] + hu;
                let ov = interval_overlap(
                    xe[t0] - self.exit_radius,
                    xe[t0] + self.exit_radius,
                    u0,
                    u1,
                );
                return (ov / du).clamp(0.0, 1.0);
            } else {
                let u0 = face_centroid[t0] - hu;
                let u1 = face_centroid[t0] + hu;
                let v0 = face_centroid[t1] - hv;
                let v1 = face_centroid[t1] + hv;
                let area = circle_rect_intersection_area(
                    xe[t0],
                    xe[t1],
                    self.exit_radius,
                    u0,
                    u1,
                    v0,
                    v1,
                );
                return (area / (du * dv)).clamp(0.0, 1.0);
            }
        }

        // Tilted nozzle fallback: allocation-free midpoint sub-cell quadrature.
        const NQ: usize = 8;
        let r2 = self.exit_radius * self.exit_radius;
        let n_v = if self.is_2d { 1usize } else { NQ };
        let mut hits = 0usize;
        for iu in 0..NQ {
            let u_off = ((iu as f64 + 0.5) / NQ as f64 - 0.5) * du;
            for iv in 0..n_v {
                let v_off = if self.is_2d {
                    0.0
                } else {
                    ((iv as f64 + 0.5) / NQ as f64 - 0.5) * dv
                };
                let mut p = face_centroid;
                p[t0] += u_off;
                p[t1] += v_off;
                let dp = [
                    p[0] - xe[0],
                    p[1] - xe[1],
                    if self.is_2d { 0.0 } else { p[2] - xe[2] },
                ];
                let sp = dp[0] * ne[0] + dp[1] * ne[1] + dp[2] * ne[2];
                let tx = dp[0] - sp * ne[0];
                let ty = dp[1] - sp * ne[1];
                let tz = if self.is_2d { 0.0 } else { dp[2] - sp * ne[2] };
                if tx * tx + ty * ty + tz * tz <= r2 {
                    hits += 1;
                }
            }
        }
        hits as f64 / (NQ * n_v) as f64
    }

    /// Sub-cell area fraction `alpha in [0, 1]` of an axisymmetric `(z, r)` face
    /// (logical x = axial `z`, logical y = radial `r >= 0`) covered by a circular
    /// nozzle centered on the symmetry axis `r = 0`.
    #[inline]
    pub fn face_area_fraction_axisym(
        &self,
        pose: &RigidPose,
        face_centroid: Vec3,
        face_normal_sf: Vec3,
        dr: f64,
    ) -> f64 {
        let fn_len = (face_normal_sf[0] * face_normal_sf[0]
            + face_normal_sf[1] * face_normal_sf[1]
            + face_normal_sf[2] * face_normal_sf[2])
            .sqrt();
        if fn_len <= 1e-15 || dr <= 0.0 {
            return 0.0;
        }
        let n_sf = [
            face_normal_sf[0] / fn_len,
            face_normal_sf[1] / fn_len,
            face_normal_sf[2] / fn_len,
        ];
        let xe = self.world_center(pose);
        let ne = self.world_normal(pose);
        let align = n_sf[0] * ne[0] + n_sf[1] * ne[1] + n_sf[2] * ne[2];
        // Any face that points forward at all carries part of a tilted, stepped exit.
        if align <= 1e-9 {
            return 0.0;
        }
        let r_mid = face_centroid[1];
        if !self.subcell_flux_weighting {
            let r_perp = (r_mid - xe[1]).abs();
            return if r_perp <= self.exit_radius { 1.0 } else { 0.0 };
        }
        let r_lo = (r_mid - 0.5 * dr).max(0.0);
        let r_hi = r_mid + 0.5 * dr;
        annulus_interval_area_fraction(r_lo, r_hi, self.exit_radius)
    }
}

/// Resource holding all moving nozzles attached to immersed rigid bodies.
#[derive(Debug, Default, Clone)]
pub struct MovingNozzles(pub Vec<MovingNozzle>);

/// Metadata for one solid ghost cell currently acting as a moving nozzle emitter.
#[derive(Debug, Clone, Copy)]
pub struct NozzleGhostInfo {
    /// Index of the nozzle in [`MovingNozzles`].
    pub nozzle_id: u32,
    /// Parent body id.
    pub body_id: u32,
    /// World-frame exhaust normal.
    pub exhaust_normal: Vec3,
    /// Sub-cell exit area fraction in `(0, 1]` (`1.0` for fully covered cells,
    /// `< 1.0` for partially covered rim cells whose face flux is area-weighted
    /// between the nozzle state and the mirrored solid wall state).
    pub area_fraction: f64,
}

/// Active solid ghost cells overridden by moving nozzle exit states, rebuilt
/// whenever the moving bodies advance.
#[derive(Debug, Default, Clone)]
pub struct MovingNozzleCells {
    /// `(cell_index, info)` for every owned solid cell participating in a nozzle
    /// exit (both fully covered `area_fraction == 1.0` and partially covered
    /// `0 < area_fraction < 1` cells).
    pub cells: Vec<(usize, NozzleGhostInfo)>,
    /// Fast O(1) lookup flag indexed by raw cell index (sized to `mesh.n_cells_total()`),
    /// `true` for fully covered nozzle cells whose ghost state holds the nozzle exit state.
    pub is_nozzle_cell: Vec<bool>,
    /// Rank-local nozzle exit area seen along the jet, `sum(alpha_f * A_f * n_f · n_e)` \[m^2\],
    /// over owned exit faces (sum across MPI ranks via `comm.all_reduce_sum_f64`).
    pub effective_area: f64,
    /// Whether the gas outside a supersonic exit of this rank has stayed above
    /// [`NozzleStateSpec::highest_outside_pressure`] for more than ten times as long as the
    /// exhaust takes to cross the exit. Results are not valid while this lasts; the flag stays
    /// set. The peak when a jet starts is usually shorter, but not always in a narrow channel.
    pub outside_pressure_too_high: bool,
    /// How long the outside pressure has been above that limit without a break \[s\].
    pub(crate) time_above_limit: f64,
    /// Flux of the nozzles into owned fluid cells in the current substep.
    pub(crate) substep_nozzle_rate: ConsVar,
    /// What the wall flux gains when the nozzles' share leaves it in the current substep.
    pub(crate) substep_wall_rate: ConsVar,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moving_body::RigidPose;

    #[test]
    fn isentropic_total_conditions_sonic_and_supersonic() {
        let gas = IdealGas::air();
        // Sonic throat M = 1.0, gamma = 1.4:
        // T_e / T_0 = 1 / 1.2 = 5/6, p_e / p_0 = (5/6)^3.5 = 0.5282817877...
        let sonic = NozzleStateSpec::TotalConditions {
            p0: 200_000.0,
            t0: 1200.0,
            mach_exit: 1.0,
        };
        let (rho_e, p_e, t_e, v_rel) = sonic.evaluate(&gas);
        assert!((t_e / 1200.0 - 5.0 / 6.0).abs() < 1e-12);
        assert!((p_e / 200_000.0 - (5.0_f64 / 6.0).powf(3.5)).abs() < 1e-12);
        assert!((rho_e - p_e / (gas.r_gas * t_e)).abs() < 1e-12);
        let a_e = (gas.gamma * gas.r_gas * t_e).sqrt();
        assert!((v_rel - a_e).abs() < 1e-10);

        // Supersonic M = 2.0: T_e / T_0 = 1 / 1.8 = 5/9
        let sup = NozzleStateSpec::TotalConditions {
            p0: 500_000.0,
            t0: 2500.0,
            mach_exit: 2.0,
        };
        let (rho_s, p_s, t_s, v_s) = sup.evaluate(&gas);
        assert!((t_s - 2500.0 / 1.8).abs() < 1e-10);
        assert!((p_s - 500_000.0 * (1.0_f64 / 1.8).powf(3.5)).abs() < 1e-6);
        assert!(rho_s > 0.0 && v_s > 2.0 * (gas.gamma * gas.r_gas * t_s).sqrt() - 1e-9);
    }

    #[test]
    fn nozzle_velocity_galilean_composition() {
        let gas = IdealGas::air();
        let spec = NozzleStateSpec::ExitState {
            rho: 1.0,
            p: 100_000.0,
            t: 100_000.0 / gas.r_gas,
            exit_speed_rel: 500.0,
        };
        let noz = MovingNozzle::new(0, [0.0, -0.5, 0.0], [0.0, -1.0, 0.0], 0.1, spec);
        let pose = RigidPose::translating([2.0, 3.0, 0.0], [0.0, -15.0, 0.0]);
        let u_cons = spec.world_cons(&gas, &gas, noz.world_velocity(&pose), noz.world_normal(&pose));
        let vel = u_cons.velocity();
        assert!(vel[0].abs() < 1e-12);
        assert!((vel[1] - (-515.0)).abs() < 1e-10);
        assert!(vel[2].abs() < 1e-12);
    }

    #[test]
    fn outside_pressure_reaches_a_subsonic_exit_only() {
        let gas = IdealGas::air();
        let with_mach = |mach_exit| NozzleStateSpec::TotalConditions {
            p0: 1.0e5,
            t0: 600.0,
            mach_exit,
        };
        let spec = with_mach(2.0);
        assert_eq!(spec.evaluate_against(&gas, 9.0e4), spec.evaluate(&gas));
        // Pressure ratio of a normal shock at Mach 2.
        let limit = spec.highest_outside_pressure(&gas) / spec.evaluate(&gas).1;
        assert!((limit - 4.5).abs() < 1e-12);
        let near = |a: (f64, f64, f64, f64), b: (f64, f64, f64, f64)| {
            [(a.0, b.0), (a.1, b.1), (a.2, b.2), (a.3, b.3)]
                .iter()
                .all(|(x, y)| (x - y).abs() < 1e-9 * y.abs().max(1e-3))
        };
        let spec = with_mach(0.5);
        // The outside pressure of another subsonic Mach number gives the state of that number.
        for mach in [0.2, 0.5, 0.9] {
            let want = with_mach(mach).evaluate(&gas);
            assert!(near(spec.evaluate_against(&gas, want.1), want), "Mach {mach}");
        }
        assert!(near(spec.evaluate_against(&gas, 1.0e3), with_mach(1.0).evaluate(&gas)));
        // A sonic exit unchokes.
        let at_09 = with_mach(0.9).evaluate(&gas);
        assert!(near(with_mach(1.0).evaluate_against(&gas, at_09.1), at_09));
        assert_eq!(spec.evaluate_against(&gas, 1.2e5).3, 0.0);
        assert_eq!(spec.evaluate_against(&gas, 1.2e5).1, 1.2e5);
    }

    #[test]
    fn covered_face_follows_the_body_at_any_depth() {
        let spec = NozzleStateSpec::TotalConditions {
            p0: 100_000.0,
            t0: 1000.0,
            mach_exit: 1.5,
        };
        let noz = MovingNozzle::new(0, [0.0, -0.5, 0.0], [0.0, -1.0, 0.0], 0.15, spec);
        let pose = RigidPose::translating([1.0, 2.0, 0.0], [0.0, -5.0, 0.0]);
        let covered = |face, n_sf| noz.face_area_fraction(&pose, face, n_sf, [0.05; 3]);
        // The exit centre is at (1.0, 1.5, 0.0).
        for depth in [0.0, 0.02, 0.2] {
            assert!((covered([1.05, 1.5 + depth, 0.0], [0.0, -1.0, 0.0]) - 1.0).abs() < 1e-12);
        }
        assert_eq!(covered([1.25, 1.5, 0.0], [0.0, -1.0, 0.0]), 0.0);
        assert_eq!(covered([1.05, 1.5, 0.0], [1.0, 0.0, 0.0]), 0.0);
    }

    #[test]
    fn circle_rect_intersection_exact_circular_area_across_resolutions_and_offsets() {
        let spec = NozzleStateSpec::TotalConditions {
            p0: 400_000.0,
            t0: 1200.0,
            mach_exit: 2.0,
        };
        let offsets = [
            (0.0, 0.0),
            (0.25, 0.17),
            (0.5, 0.5),
            (0.73, 0.41),
            (0.91, 0.83),
        ];
        let radii = [0.025, 0.09, 0.145];
        let grids = [18usize, 24, 30];

        let mut stair_min_rel = f64::INFINITY;
        let mut stair_max_rel = f64::NEG_INFINITY;

        for &r in &radii {
            let exact_area = std::f64::consts::PI * r * r;
            let noz_sub = MovingNozzle::new(0, [0.0, -0.2, 0.0], [0.0, -1.0, 0.0], r, spec)
                .into_3d()
                .with_subcell_flux_weighting(true);
            let noz_stair = MovingNozzle::new(0, [0.0, -0.2, 0.0], [0.0, -1.0, 0.0], r, spec)
                .into_3d()
                .with_subcell_flux_weighting(false);

            assert!((noz_sub.analytic_exit_area(1.0) - exact_area).abs() < 1e-15);

            for &n in &grids {
                let h = 1.0 / n as f64;
                let face_area = h * h;
                for &(ox, oz) in &offsets {
                    let pose = RigidPose::stationary([0.5 + ox * h, 0.7, 0.5 + oz * h]);
                    let mut sum_sub = 0.0;
                    let mut sum_stair = 0.0;
                    for ix in 0..n {
                        let fx = (ix as f64 + 0.5) * h;
                        for iz in 0..n {
                            let fz = (iz as f64 + 0.5) * h;
                            let fc = [fx, 0.5, fz];
                            let a_sub = noz_sub.face_area_fraction(
                                &pose,
                                fc,
                                [0.0, -1.0, 0.0],
                                [h, h, h],
                            );
                            assert!(
                                (0.0..=1.0).contains(&a_sub),
                                "alpha out of [0,1]: {a_sub}"
                            );
                            sum_sub += a_sub * face_area;

                            let a_stair = noz_stair.face_area_fraction(
                                &pose,
                                fc,
                                [0.0, -1.0, 0.0],
                                [h, h, h],
                            );
                            sum_stair += a_stair * face_area;
                        }
                    }
                    let rel_sub = (sum_sub - exact_area).abs() / exact_area;
                    assert!(
                        rel_sub < 1e-13,
                        "sub-cell area mismatch at r={r} n={n} off=({ox},{oz}): got {sum_sub:.15e} vs {exact_area:.15e} (rel={rel_sub:.3e})"
                    );
                    if (r - 0.09).abs() < 1e-12 {
                        let rel_signed = (sum_stair - exact_area) / exact_area;
                        stair_min_rel = stair_min_rel.min(rel_signed);
                        stair_max_rel = stair_max_rel.max(rel_signed);
                    }
                }
            }
        }

        // Non-vacuity: binary staircasing at r=0.09 across 18/24/30 grids & offsets
        // exhibits large >25% peak-to-peak area sensitivity.
        let stair_spread = stair_max_rel - stair_min_rel;
        assert!(
            stair_spread > 0.25,
            "expected >25% staircasing sensitivity at r=0.09 across 18/24/30 grids, got {:.1}% (min={:.1}%, max={:.1}%)",
            100.0 * stair_spread,
            100.0 * stair_min_rel,
            100.0 * stair_max_rel,
        );
    }

    #[test]
    fn slit_2d_and_axisym_area_conservation_across_offsets() {
        let spec = NozzleStateSpec::TotalConditions {
            p0: 300_000.0,
            t0: 1000.0,
            mach_exit: 1.5,
        };
        let r = 0.09;
        let dz = 0.05;
        let noz_2d = MovingNozzle::new(0, [0.0, -0.2, 0.0], [0.0, -1.0, 0.0], r, spec);
        let exact_2d = noz_2d.analytic_exit_area(dz);

        for &n in &[18usize, 24, 30] {
            let h = 1.0 / n as f64;
            for &ox in &[0.0, 0.19, 0.5, 0.81] {
                let pose = RigidPose::stationary([0.5 + ox * h, 0.7, 0.025]);
                let mut sum_2d = 0.0;
                for ix in 0..n {
                    let fx = (ix as f64 + 0.5) * h;
                    let a = noz_2d.face_area_fraction(
                        &pose,
                        [fx, 0.5, 0.025],
                        [0.0, -1.0, 0.0],
                        [h, h, dz],
                    );
                    sum_2d += a * h * dz;
                }
                let rel = (sum_2d - exact_2d).abs() / exact_2d;
                assert!(rel < 1e-13, "2D slit area error {rel:.3e} at n={n}, ox={ox}");
            }
        }

        // Axisymmetric circular nozzle centered on r = 0 pointing in -z.
        let noz_ax = MovingNozzle::new(0, [-0.2, 0.0, 0.0], [-1.0, 0.0, 0.0], r, spec);
        let pose_ax = RigidPose::stationary([0.7, 0.0, 0.0]);
        let exact_circ = std::f64::consts::PI * r * r;
        for &nr in &[18usize, 24, 30] {
            let dr = 0.5 / nr as f64;
            let mut sum_ax = 0.0;
            for jr in 0..nr {
                let r_mid = (jr as f64 + 0.5) * dr;
                let a = noz_ax.face_area_fraction_axisym(
                    &pose_ax,
                    [0.5, r_mid, 0.0],
                    [-1.0, 0.0, 0.0],
                    dr,
                );
                let face_area = std::f64::consts::TAU * r_mid * dr;
                sum_ax += a * face_area;
            }
            let rel = (sum_ax - exact_circ).abs() / exact_circ;
            assert!(rel < 1e-13, "axisym circular area error {rel:.3e} at nr={nr}");
        }
    }

    #[test]
    fn tilted_nozzle_blows_through_forward_faces_only() {
        let spec = NozzleStateSpec::TotalConditions {
            p0: 250_000.0,
            t0: 900.0,
            mach_exit: 1.5,
        };
        let noz = MovingNozzle::new(0, [0.0, -0.2, 0.0], [0.0, -1.0, 0.0], 0.10, spec).into_3d();
        let pose = RigidPose {
            position: [0.5, 0.7, 0.5],
            velocity: [0.0; 3],
            angle_z: 20.0_f64.to_radians(),
            omega: [0.0; 3],
        };
        let xe = noz.world_center(&pose);
        let h = 0.05;
        let a_center = noz.face_area_fraction(&pose, xe, [0.0, -1.0, 0.0], [h, h, h]);
        let a_far = noz.face_area_fraction(
            &pose,
            [xe[0] + 0.25, xe[1], xe[2]],
            [0.0, -1.0, 0.0],
            [h, h, h],
        );
        // The jet leans towards +x, so the +x side of a step is part of the exit.
        let a_forward = noz.face_area_fraction(&pose, xe, [1.0, 0.0, 0.0], [h, h, h]);
        let a_backward = noz.face_area_fraction(&pose, xe, [-1.0, 0.0, 0.0], [h, h, h]);
        assert!(a_center > 0.9 && a_center <= 1.0);
        assert_eq!(a_far, 0.0);
        assert_eq!(a_forward, 1.0);
        assert_eq!(a_backward, 0.0);
    }
}
