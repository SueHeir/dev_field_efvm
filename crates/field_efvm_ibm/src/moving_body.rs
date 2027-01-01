//! Prescribed-motion rigid-body immersed boundary method with conservative
//! fresh-cell / covered-cell treatment, exact discrete flux/mask budget
//! accounting, and MPI-invariant post-IBM halo exchange.
//!
//! # Physics & Numerical Design
//!
//! 1. **Prescribed rigid-body kinematics ([`MovingRigidBody`], [`PrescribedMotion`])**:
//!    Each body carries an analytic shape in body-local coordinates
//!    ([`RigidBodyShape`]: 2-D cylinder, 3-D sphere, 2-D rounded box / lander
//!    hull, or 2-D vertical capsule) and a [`PrescribedMotion`] law supplying
//!    position, translational velocity, optional z-axis rotation angle, and
//!    angular velocity at any simulation time `t`.
//!
//! 2. **Step-synchronized topology updates (RK3-safe)**:
//!    The solid mask (`SolidMask`) and fresh/covered cell transitions are updated
//!    **once per full time step** (at `RkStage::First`), before `CfdState::save_state`
//!    snapshots `u0`. All substages of TVD-RK3 therefore operate on the exact
//!    same fluid domain, avoiding any convex-combination mismatch between `u0`
//!    and `u`.
//!
//! 3. **Freshly cleared / freshly covered cell treatment ([`FreshCellPolicy`])**:
//!    - **Freshly covered** (fluid → solid): the cell's conserved inventory
//!      `V_c * U_c` is recorded in [`IbmBudget::covered_removed`] before the cell
//!      is masked solid.
//!    - **Freshly cleared** (solid → fluid): reconstructed after `Halo` +
//!      `Boundary` so cross-rank neighbors are current. Primitive density,
//!      pressure, and temperature `(rho, p, T)` are averaged over adjacent
//!      *persistently fluid* cells (face neighbors first, then 26-neighbors, then
//!      outward-normal trilinear sample, then ambient fallback), guaranteeing
//!      strict positivity (`rho > 0, p > 0, T > 0`). Velocity is linearly
//!      interpolated between the rigid wall velocity `v_wall` at the wall
//!      footprint and the neighbor fluid velocity, preserving **Galilean
//!      invariance** under a uniform frame shift `u -> u + U_0, v_wall -> v_wall + U_0`.
//!    - Under [`FreshCellPolicy::ConservativeRedistribute`], the per-step net
//!      mask-flip imbalance `Q_cov - Q_fresh` of all ranks is redistributed across
//!      the persistently-fluid neighbor cells of all ranks with a positivity-preserving
//!      limiter (`rho' >= 0.2 * rho`, `p' >= 0.2 * p`).
//!    - In both policies, [`IbmBudget`] tracks every term of the exact discrete
//!      conservation identity:
//!      ```text
//!      Q_fluid(t) - Q_fluid(0)
//!          = domain_boundary_flux + ibm_wall_flux + nozzle_flux
//!            + fresh_added - covered_removed + redistributed
//!      ```
//!      which closes to machine precision (`~1e-13` relative) for all five
//!      conserved variables on 1 or N MPI ranks.
//!
//! 4. **MPI rank invariance**:
//!    Cells uncovered by the motion are reconstructed by their owner and copied to
//!    the neighbours before any mirror samples them. After writing mirrored solid
//!    ghost states and moving-nozzle exit states in `PreFlux`, the plugin runs `halo_exchange_forward_all` so neighbor ranks
//!    see the exact current ghost/nozzle states before `Flux` evaluates any
//!    cross-rank face.

use crate::moving_nozzle::{MovingNozzle, MovingNozzleCells, MovingNozzles, NozzleGhostInfo};
use crate::force_sum::{at_domain_edge, Span};
use crate::seam_fill::SeamFill;
use crate::{
    exchange_wall_temperature, fill_seam_ghosts, image_at_wall_distance, mark_solid,
    refuse_unreachable_samples, sample_trilinear,
    update_marker_force, wall_force_system, wrapped_axes, IbmGhostCells, IbmGhostInfo, IbmMarker, IbmMarkers, MarkerForce,
    SealedBodyWalls, SolidWallVelocity, TractionSample, WallForce,
};
use field_efvm_boundary::BoundaryRegistry;
use field_efvm_eos::{
    solve_radiative_equilibrium_temperature, thermal_conductivity_cp, Eos, EosResource, IdealGas,
    Prandtl, TransportModel, Viscosity,
};
use field_efvm_riemann::{axis_and_sign, physical_flux, RiemannFlux};
use field_efvm_solver::{
    apply_wall_temperature, cons_admissible, muscl_face_states, viscous_cell_states_pr,
    viscous_face_flux, viscous_neighbour_thermal_at_stretched, ViscousCellState,
    MusclSlopes, RiemannFluxResource, RkStage, SolverConfig, SolverState, TimeIntegratorResource,
};
use field_efvm_state::{
    CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal, WallFaceTemperatures,
};
use field_core::{
    halo_exchange_forward_all, register_field_data, FieldRegistry, MeshScheduleSet,
    StructuredMesh, UniformMesh, Vec3,
};
use grass_app::prelude::*;
use grass_mpi::{CommBackend, CommResource};
use grass_scheduler::{Local, Res, ResMut, ScheduleSet};
use std::collections::HashMap;
use std::marker::PhantomData;
use std::sync::Arc;

// ─── Rigid-body pose & prescribed kinematics ─────────────────────────────────

/// Instantaneous rigid-body pose and velocity in 3-D (translation + optional
/// z-axis rotation).
#[derive(Debug, Clone, Copy, Default)]
pub struct RigidPose {
    pub position: Vec3,
    pub velocity: Vec3,
    /// Rotation angle about the +z axis \[rad\].
    pub angle_z: f64,
    /// Angular velocity vector \[rad/s\] (typically `[0.0, 0.0, omega_z]`).
    pub omega: Vec3,
}

impl RigidPose {
    /// Stationary body at `position` with zero rotation.
    pub fn stationary(position: Vec3) -> Self {
        Self {
            position,
            velocity: [0.0; 3],
            angle_z: 0.0,
            omega: [0.0; 3],
        }
    }

    /// Purely translating body at `position` moving with `velocity`.
    pub fn translating(position: Vec3, velocity: Vec3) -> Self {
        Self {
            position,
            velocity,
            angle_z: 0.0,
            omega: [0.0; 3],
        }
    }

    /// Transform a world-frame point into body-local coordinates.
    #[inline]
    pub fn world_to_local(&self, p: Vec3) -> Vec3 {
        let dx = p[0] - self.position[0];
        let dy = p[1] - self.position[1];
        let dz = p[2] - self.position[2];
        if self.angle_z == 0.0 {
            [dx, dy, dz]
        } else {
            let (s, c) = self.angle_z.sin_cos();
            [c * dx + s * dy, -s * dx + c * dy, dz]
        }
    }

    /// Transform a body-local point into world coordinates.
    #[inline]
    pub fn local_to_world(&self, p_local: Vec3) -> Vec3 {
        if self.angle_z == 0.0 {
            [
                self.position[0] + p_local[0],
                self.position[1] + p_local[1],
                self.position[2] + p_local[2],
            ]
        } else {
            let (s, c) = self.angle_z.sin_cos();
            [
                self.position[0] + c * p_local[0] - s * p_local[1],
                self.position[1] + s * p_local[0] + c * p_local[1],
                self.position[2] + p_local[2],
            ]
        }
    }

    /// Rotate a body-local direction vector into world coordinates.
    #[inline]
    pub fn local_dir_to_world(&self, d_local: Vec3) -> Vec3 {
        if self.angle_z == 0.0 {
            d_local
        } else {
            let (s, c) = self.angle_z.sin_cos();
            [
                c * d_local[0] - s * d_local[1],
                s * d_local[0] + c * d_local[1],
                d_local[2],
            ]
        }
    }

    /// Rigid-body surface velocity `v + omega × (p - position)` at world point `p`.
    #[inline]
    pub fn wall_velocity(&self, p_world: Vec3) -> Vec3 {
        let r = [
            p_world[0] - self.position[0],
            p_world[1] - self.position[1],
            p_world[2] - self.position[2],
        ];
        let w = self.omega;
        [
            self.velocity[0] + w[1] * r[2] - w[2] * r[1],
            self.velocity[1] + w[2] * r[0] - w[0] * r[2],
            self.velocity[2] + w[0] * r[1] - w[1] * r[0],
        ]
    }
}

/// Prescribed-motion trajectory for a rigid body.
#[derive(Clone)]
pub enum PrescribedMotion {
    /// Fixed pose at all times.
    Stationary { position: Vec3, angle_z: f64 },
    /// Constant translational velocity (and optional constant z-spin).
    ConstantVelocity {
        x0: Vec3,
        velocity: Vec3,
        angle_z: f64,
        omega_z: f64,
    },
    /// Stationary for `t < t_start`, then constant velocity `velocity` for `t >= t_start`.
    ImpulsiveStart {
        x0: Vec3,
        velocity: Vec3,
        t_start: f64,
    },
    /// Constant acceleration `x(t) = x0 + v0*t + 0.5*a*t^2`, optionally clamped
    /// to stop at `y >= y_min` (useful for a descending vehicle approaching a ground wall).
    ConstantAcceleration {
        x0: Vec3,
        v0: Vec3,
        accel: Vec3,
        y_min: Option<f64>,
    },
    /// Sinusoidal oscillation `x(t) = x0 + amplitude * sin(omega * t + phase)`.
    Sinusoidal {
        x0: Vec3,
        amplitude: Vec3,
        omega: f64,
        phase: f64,
    },
    /// User-supplied trajectory function `t -> RigidPose`.
    Custom(Arc<dyn Fn(f64) -> RigidPose + Send + Sync>),
}

impl std::fmt::Debug for PrescribedMotion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Stationary { position, angle_z } => f
                .debug_struct("Stationary")
                .field("position", position)
                .field("angle_z", angle_z)
                .finish(),
            Self::ConstantVelocity {
                x0,
                velocity,
                angle_z,
                omega_z,
            } => f
                .debug_struct("ConstantVelocity")
                .field("x0", x0)
                .field("velocity", velocity)
                .field("angle_z", angle_z)
                .field("omega_z", omega_z)
                .finish(),
            Self::ImpulsiveStart {
                x0,
                velocity,
                t_start,
            } => f
                .debug_struct("ImpulsiveStart")
                .field("x0", x0)
                .field("velocity", velocity)
                .field("t_start", t_start)
                .finish(),
            Self::ConstantAcceleration {
                x0,
                v0,
                accel,
                y_min,
            } => f
                .debug_struct("ConstantAcceleration")
                .field("x0", x0)
                .field("v0", v0)
                .field("accel", accel)
                .field("y_min", y_min)
                .finish(),
            Self::Sinusoidal {
                x0,
                amplitude,
                omega,
                phase,
            } => f
                .debug_struct("Sinusoidal")
                .field("x0", x0)
                .field("amplitude", amplitude)
                .field("omega", omega)
                .field("phase", phase)
                .finish(),
            Self::Custom(_) => f.write_str("Custom(<fn>)"),
        }
    }
}

impl PrescribedMotion {
    /// Evaluate the rigid-body pose at simulation time `t`.
    pub fn pose_at(&self, t: f64) -> RigidPose {
        match self {
            Self::Stationary { position, angle_z } => RigidPose {
                position: *position,
                velocity: [0.0; 3],
                angle_z: *angle_z,
                omega: [0.0; 3],
            },
            Self::ConstantVelocity {
                x0,
                velocity,
                angle_z,
                omega_z,
            } => RigidPose {
                position: [
                    x0[0] + velocity[0] * t,
                    x0[1] + velocity[1] * t,
                    x0[2] + velocity[2] * t,
                ],
                velocity: *velocity,
                angle_z: angle_z + omega_z * t,
                omega: [0.0, 0.0, *omega_z],
            },
            Self::ImpulsiveStart {
                x0,
                velocity,
                t_start,
            } => {
                if t < *t_start {
                    RigidPose::stationary(*x0)
                } else {
                    let dt = t - *t_start;
                    RigidPose::translating(
                        [
                            x0[0] + velocity[0] * dt,
                            x0[1] + velocity[1] * dt,
                            x0[2] + velocity[2] * dt,
                        ],
                        *velocity,
                    )
                }
            }
            Self::ConstantAcceleration {
                x0,
                v0,
                accel,
                y_min,
            } => {
                let mut pos = [
                    x0[0] + v0[0] * t + 0.5 * accel[0] * t * t,
                    x0[1] + v0[1] * t + 0.5 * accel[1] * t * t,
                    x0[2] + v0[2] * t + 0.5 * accel[2] * t * t,
                ];
                let mut vel = [
                    v0[0] + accel[0] * t,
                    v0[1] + accel[1] * t,
                    v0[2] + accel[2] * t,
                ];
                if let Some(ymin) = *y_min {
                    if pos[1] <= ymin {
                        pos[1] = ymin;
                        if vel[1] < 0.0 {
                            vel[1] = 0.0;
                        }
                    }
                }
                RigidPose::translating(pos, vel)
            }
            Self::Sinusoidal {
                x0,
                amplitude,
                omega,
                phase,
            } => {
                let arg = omega * t + phase;
                let (s, c) = arg.sin_cos();
                RigidPose::translating(
                    [
                        x0[0] + amplitude[0] * s,
                        x0[1] + amplitude[1] * s,
                        x0[2] + amplitude[2] * s,
                    ],
                    [
                        amplitude[0] * omega * c,
                        amplitude[1] * omega * c,
                        amplitude[2] * omega * c,
                    ],
                )
            }
            Self::Custom(f) => f(t),
        }
    }
}

// ─── Rigid-body shapes (body-local Euclidean SDFs) ───────────────────────────

/// Analytic rigid-body shape defined in body-local coordinates (centered at the
/// local origin). All variants provide exact 1-Lipschitz Euclidean SDFs.
#[derive(Debug, Clone, Copy)]
pub enum RigidBodyShape {
    /// Z-aligned infinite circular cylinder (2-D xy-plane disc).
    Cylinder2D { radius: f64 },
    /// 3-D sphere.
    Sphere { radius: f64 },
    /// 2-D rounded rectangle (z-infinite), suitable for a lander / capsule hull
    /// with a flat base where a moving nozzle exit plane can be mounted.
    RoundedBox2D {
        /// Half-width in x and half-height in y `[hx, hy]`.
        half_extents: [f64; 2],
        /// Corner rounding radius (`0 <= corner_radius < min(hx, hy)`).
        corner_radius: f64,
    },
    /// 2-D vertical capsule (two semicircles of `radius` joined by a vertical
    /// straight section of height `2 * half_straight`).
    Capsule2D { radius: f64, half_straight: f64 },
}

impl RigidBodyShape {
    /// Exact Euclidean signed distance in body-local coordinates (negative inside).
    #[inline]
    pub fn signed_distance_local(&self, p: Vec3) -> f64 {
        match *self {
            Self::Cylinder2D { radius } => (p[0] * p[0] + p[1] * p[1]).sqrt() - radius,
            Self::Sphere { radius } => (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() - radius,
            Self::RoundedBox2D {
                half_extents: [hx, hy],
                corner_radius: r,
            } => {
                let bx = (hx - r).max(0.0);
                let by = (hy - r).max(0.0);
                let qx = p[0].abs() - bx;
                let qy = p[1].abs() - by;
                let out = (qx.max(0.0).powi(2) + qy.max(0.0).powi(2)).sqrt();
                let ins = qx.max(qy).min(0.0);
                out + ins - r
            }
            Self::Capsule2D {
                radius,
                half_straight,
            } => {
                let yc = p[1].clamp(-half_straight, half_straight);
                let dx = p[0];
                let dy = p[1] - yc;
                (dx * dx + dy * dy).sqrt() - radius
            }
        }
    }

    /// Outward unit surface normal in body-local coordinates.
    #[inline]
    pub fn normal_local(&self, p: Vec3) -> Vec3 {
        match *self {
            Self::Cylinder2D { .. } => {
                let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
                if r < 1e-12 {
                    [1.0, 0.0, 0.0]
                } else {
                    [p[0] / r, p[1] / r, 0.0]
                }
            }
            Self::Sphere { .. } => {
                let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                if r < 1e-12 {
                    [1.0, 0.0, 0.0]
                } else {
                    [p[0] / r, p[1] / r, p[2] / r]
                }
            }
            Self::RoundedBox2D { .. } | Self::Capsule2D { .. } => {
                // Central-difference gradient of exact 2-D SDF.
                let h = 1e-7;
                let gx = self.signed_distance_local([p[0] + h, p[1], p[2]])
                    - self.signed_distance_local([p[0] - h, p[1], p[2]]);
                let gy = self.signed_distance_local([p[0], p[1] + h, p[2]])
                    - self.signed_distance_local([p[0], p[1] - h, p[2]]);
                let len = (gx * gx + gy * gy).sqrt();
                if len < 1e-15 {
                    [0.0, 1.0, 0.0]
                } else {
                    [gx / len, gy / len, 0.0]
                }
            }
        }
    }

    /// Generate analytic surface markers `(local_pos, local_normal, area)` for
    /// refinement-independent drag/lift integration. The markers of a 2-D shape start at
    /// `z_lo`, relative to the body.
    pub fn generate_local_markers(
        &self,
        n_markers: usize,
        lz: f64,
        z_lo: f64,
        n_z: usize,
    ) -> Vec<(Vec3, Vec3, f64)> {
        let mut out = Vec::new();
        let nz = n_z.max(1);
        match *self {
            Self::Cylinder2D { radius } => {
                let nt = n_markers.max(32);
                let area = 2.0 * std::f64::consts::PI * radius * lz / (nt * nz) as f64;
                for it in 0..nt {
                    let th = 2.0 * std::f64::consts::PI * (it as f64 + 0.5) / nt as f64;
                    let (nx, ny) = (th.cos(), th.sin());
                    for iz in 0..nz {
                        let z = z_lo + (iz as f64 + 0.5) * lz / nz as f64;
                        out.push(([radius * nx, radius * ny, z], [nx, ny, 0.0], area));
                    }
                }
            }
            Self::Sphere { radius } => {
                let n = n_markers.max(64);
                let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
                let area = 4.0 * std::f64::consts::PI * radius * radius / n as f64;
                for m in 0..n {
                    let zr = 1.0 - 2.0 * (m as f64 + 0.5) / n as f64;
                    let rr = (1.0 - zr * zr).max(0.0).sqrt();
                    let phi = golden * m as f64;
                    let dir = [rr * phi.cos(), rr * phi.sin(), zr];
                    let pos = [radius * dir[0], radius * dir[1], radius * dir[2]];
                    out.push((pos, dir, area));
                }
            }
            Self::RoundedBox2D {
                half_extents: [hx, hy],
                corner_radius: r,
            } => {
                let bx = (hx - r).max(0.0);
                let by = (hy - r).max(0.0);
                let perim = 4.0 * bx + 4.0 * by + 2.0 * std::f64::consts::PI * r;
                let nt = n_markers.max(64);
                let ds = perim / nt as f64;
                let area = ds * lz / nz as f64;
                // Walk counter-clockwise around the perimeter:
                // bottom straight, BR arc, right straight, TR arc, top straight, TL arc, left straight, BL arc.
                let segs = [
                    2.0 * bx,
                    0.5 * std::f64::consts::PI * r,
                    2.0 * by,
                    0.5 * std::f64::consts::PI * r,
                    2.0 * bx,
                    0.5 * std::f64::consts::PI * r,
                    2.0 * by,
                    0.5 * std::f64::consts::PI * r,
                ];
                for it in 0..nt {
                    let s = (it as f64 + 0.5) * ds;
                    let (px, py, nx, ny) = if s < segs[0] {
                        (-bx + s, -hy, 0.0, -1.0)
                    } else if s < segs[0] + segs[1] {
                        let a = -0.5 * std::f64::consts::PI + (s - segs[0]) / r.max(1e-12);
                        (bx + r * a.cos(), -by + r * a.sin(), a.cos(), a.sin())
                    } else {
                        // Cumulative arc-length segment lookup.
                        let mut rem = s - segs[0] - segs[1];
                        if rem < segs[2] {
                            (hx, -by + rem, 1.0, 0.0)
                        } else if rem < segs[2] + segs[3] {
                            rem -= segs[2];
                            let a = rem / r.max(1e-12);
                            (bx + r * a.cos(), by + r * a.sin(), a.cos(), a.sin())
                        } else if rem < segs[2] + segs[3] + segs[4] {
                            rem -= segs[2] + segs[3];
                            (bx - rem, hy, 0.0, 1.0)
                        } else if rem < segs[2] + segs[3] + segs[4] + segs[5] {
                            rem -= segs[2] + segs[3] + segs[4];
                            let a = 0.5 * std::f64::consts::PI + rem / r.max(1e-12);
                            (-bx + r * a.cos(), by + r * a.sin(), a.cos(), a.sin())
                        } else if rem < segs[2] + segs[3] + segs[4] + segs[5] + segs[6] {
                            rem -= segs[2] + segs[3] + segs[4] + segs[5];
                            (-hx, by - rem, -1.0, 0.0)
                        } else {
                            rem -= segs[2] + segs[3] + segs[4] + segs[5] + segs[6];
                            let a = std::f64::consts::PI + rem / r.max(1e-12);
                            (-bx + r * a.cos(), -by + r * a.sin(), a.cos(), a.sin())
                        }
                    };
                    for iz in 0..nz {
                        let z = z_lo + (iz as f64 + 0.5) * lz / nz as f64;
                        out.push(([px, py, z], [nx, ny, 0.0], area));
                    }
                }
            }
            Self::Capsule2D {
                radius: r,
                half_straight: hs,
            } => {
                // Equivalent to RoundedBox2D with hx = r, hy = r + hs, corner_radius = r.
                let equiv = Self::RoundedBox2D {
                    half_extents: [r, r + hs],
                    corner_radius: r,
                };
                return equiv.generate_local_markers(n_markers, lz, z_lo, n_z);
            }
        }
        out
    }
}

/// One prescribed-motion rigid immersed body.
#[derive(Debug, Clone)]
pub struct MovingRigidBody {
    pub id: u32,
    pub shape: RigidBodyShape,
    pub motion: PrescribedMotion,
    pub pose: RigidPose,
}

impl MovingRigidBody {
    /// Construct a moving body initialized at `t = 0.0`.
    pub fn new(id: u32, shape: RigidBodyShape, motion: PrescribedMotion) -> Self {
        let pose = motion.pose_at(0.0);
        Self {
            id,
            shape,
            motion,
            pose,
        }
    }

    /// Advance the body pose to simulation time `t`.
    #[inline]
    pub fn update(&mut self, t: f64) {
        self.pose = self.motion.pose_at(t);
    }

    /// World-frame signed distance (negative inside).
    #[inline]
    pub fn signed_distance(&self, p_world: Vec3) -> f64 {
        self.shape.signed_distance_local(self.pose.world_to_local(p_world))
    }

    /// World-frame outward unit surface normal.
    #[inline]
    pub fn normal(&self, p_world: Vec3) -> Vec3 {
        let nl = self.shape.normal_local(self.pose.world_to_local(p_world));
        self.pose.local_dir_to_world(nl)
    }

    /// Rigid-body surface velocity at `p_world`.
    #[inline]
    pub fn wall_velocity(&self, p_world: Vec3) -> Vec3 {
        self.pose.wall_velocity(p_world)
    }
}

/// Resource holding all prescribed-motion rigid bodies.
#[derive(Debug, Default, Clone)]
pub struct MovingBodies(pub Vec<MovingRigidBody>);

// ─── Fresh-cell / covered-cell policy & exact conservation budget ────────────

/// Treatment of freshly cleared (solid → fluid) and freshly covered (fluid → solid)
/// cells when a rigid body moves across the Eulerian grid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FreshCellPolicy {
    /// Galilean-invariant primitive reconstruction for freshly cleared cells
    /// (zero-gradient `rho, p, T` averaged from persistently-fluid neighbors;
    /// linear velocity interpolation between `v_wall` and neighbor fluid velocity),
    /// with exact per-step inventory accounting in [`IbmBudget`].
    #[default]
    NormalInterpolated,
    /// Same positive Galilean-invariant reconstruction, followed by
    /// positivity-preserving redistribution of the per-step net mask-flip
    /// imbalance `(Q_covered - Q_fresh)` into the persistently-fluid neighbor
    /// cells, over all ranks (clamped so every neighbor keeps `rho' >= 0.2 * rho` and
    /// `p' >= 0.2 * p`). Any unredistributed remainder stays in [`IbmBudget`].
    ConservativeRedistribute,
}

/// Exact discrete mass / momentum / energy budget ledger for moving-body IBM
/// simulations (with or without attached moving nozzles).
///
/// At every completed step, the global fluid inventory satisfies:
/// ```text
/// current_fluid - initial_fluid
///     == domain_boundary_flux + ibm_wall_flux + nozzle_flux + hoop_source
///        + fresh_added - covered_removed + redistributed
/// ```
/// to machine precision (`~1e-13` relative) on 1 or N MPI ranks (after calling
/// [`IbmBudget::all_reduce`]). For Cartesian runs `hoop_source` is identically
/// zero; for axisymmetric `(r, z)` runs it tracks the radial-momentum
/// hoop-pressure volumetric source `∫_fluid (p / r) dV`.
#[derive(Debug, Clone, Copy, Default)]
pub struct IbmBudget {
    /// Initial fluid conserved integral `sum_{c in Omega_f(0)} V_c U_c`.
    pub initial_fluid: ConsVar,
    /// Latest fluid conserved integral `sum_{c in Omega_f(t)} V_c U_c`.
    pub current_fluid: ConsVar,
    /// Cumulative discrete flux entering the fluid across outer domain boundaries.
    pub domain_boundary_flux: ConsVar,
    /// Cumulative discrete flux entering the fluid across solid-wall IBM faces.
    pub ibm_wall_flux: ConsVar,
    /// Cumulative discrete flux entering the fluid across moving-nozzle faces.
    pub nozzle_flux: ConsVar,
    /// Cumulative axisymmetric radial-momentum hoop-pressure source
    /// `∫_fluid (p / r) dV dt` (zero in Cartesian coordinates).
    pub hoop_source: ConsVar,
    /// Cumulative conserved inventory removed when fluid cells become solid.
    pub covered_removed: ConsVar,
    /// Cumulative conserved inventory added when solid cells become fluid.
    pub fresh_added: ConsVar,
    /// Cumulative conserved inventory added to persistently-fluid neighbors by
    /// [`FreshCellPolicy::ConservativeRedistribute`].
    pub redistributed: ConsVar,
    /// Total count of freshly covered cell transitions on this rank.
    pub n_covered_total: u64,
    /// Total count of freshly cleared cell transitions on this rank.
    pub n_fresh_total: u64,
}

impl IbmBudget {
    /// Net conserved inventory change from mask flips + redistribution.
    pub fn mask_flip_net(&self) -> ConsVar {
        self.fresh_added - self.covered_removed + self.redistributed
    }

    /// Expected current fluid inventory from initial state + all tracked fluxes + mask flips.
    pub fn expected_fluid(&self) -> ConsVar {
        self.initial_fluid
            + self.domain_boundary_flux
            + self.ibm_wall_flux
            + self.nozzle_flux
            + self.hoop_source
            + self.mask_flip_net()
    }

    /// Discrete conservation closure residual `current_fluid - expected_fluid`.
    pub fn closure_error(&self) -> ConsVar {
        self.current_fluid - self.expected_fluid()
    }

    /// Sum every budget field across all MPI ranks.
    pub fn all_reduce(&self, comm: &dyn CommBackend) -> Self {
        let sum_cons = |c: ConsVar| ConsVar {
            rho: comm.all_reduce_sum_f64(c.rho),
            rho_u: comm.all_reduce_sum_f64(c.rho_u),
            rho_v: comm.all_reduce_sum_f64(c.rho_v),
            rho_w: comm.all_reduce_sum_f64(c.rho_w),
            rho_e: comm.all_reduce_sum_f64(c.rho_e),
        };
        Self {
            initial_fluid: sum_cons(self.initial_fluid),
            current_fluid: sum_cons(self.current_fluid),
            domain_boundary_flux: sum_cons(self.domain_boundary_flux),
            ibm_wall_flux: sum_cons(self.ibm_wall_flux),
            nozzle_flux: sum_cons(self.nozzle_flux),
            hoop_source: sum_cons(self.hoop_source),
            covered_removed: sum_cons(self.covered_removed),
            fresh_added: sum_cons(self.fresh_added),
            redistributed: sum_cons(self.redistributed),
            n_covered_total: comm.all_reduce_sum_f64(self.n_covered_total as f64).round() as u64,
            n_fresh_total: comm.all_reduce_sum_f64(self.n_fresh_total as f64).round() as u64,
        }
    }
}

/// Internal per-step bookkeeping for mask transitions and fallback states.
struct MovingMaskState {
    initialized: bool,
    ambient_fallback: ConsVar,
    stagnant_fallback: ConsVar,
    policy: FreshCellPolicy,
    wall_thermal: SolidWallThermal,
    /// The gas of the run, for the relations at a nozzle exit. `None` if it is not calorically
    /// perfect; then there is no nozzle.
    gas: Option<IdealGas>,
    /// The gas of the run as the viscous operator sees it, if there is no [`IdealGas`].
    eos: Option<Arc<dyn Eos>>,
    /// What the last viscous flux used besides, for the viscous budget.
    transport: Option<TransportModel>,
    wall_temperatures: HashMap<(usize, usize), f64>,
    n_markers: usize,
    axisymmetric: bool,
    prev_solid: Vec<bool>,
    step_covered: Vec<(usize, [usize; 3], ConsVar, f64)>,
    step_fresh: Vec<(usize, [usize; 3], f64)>,
}

// ─── Helper routines ─────────────────────────────────────────────────────────

/// Compute the conserved integral over all owned fluid cells on this rank.
fn fluid_inventory<M: StructuredMesh>(mesh: &M, state: &CfdState, mask: &SolidMask) -> ConsVar {
    let [ni, nj, nk] = mesh.dims();
    let mut tot = ConsVar::ZERO;
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                if !mask.solid[c] {
                    tot += state.u[c] * mesh.cell_volume(c);
                }
            }
        }
    }
    tot
}

/// Local cell extents `[dx, dy, dz]` for a local cell on any [`StructuredMesh`].
#[inline]
fn cell_extents<M: StructuredMesh>(mesh: &M, cell: usize) -> Vec3 {
    let ng = mesh.n_ghost();
    let dims = mesh.dims();
    if let Some((lo, t)) = mesh.locate(mesh.cell_centroid(cell)) {
        let pick = |axis: usize| -> f64 {
            let raw = if t[axis] >= 0.5 { lo[axis] + 1 } else { lo[axis] };
            let idx_int = raw.saturating_sub(ng).min(dims[axis].saturating_sub(1));
            mesh.spacing(axis, idx_int)
        };
        [pick(0), pick(1), pick(2)]
    } else {
        [mesh.spacing(0, 0), mesh.spacing(1, 0), mesh.spacing(2, 0)]
    }
}

/// The body whose surface is nearest to `x`.
fn nearest_body(bodies: &MovingBodies, x: Vec3) -> Option<&MovingRigidBody> {
    let distance = |b: &MovingRigidBody| b.signed_distance(x).abs();
    let mut bodies = bodies.0.iter();
    let first = bodies.next()?;
    Some(bodies.fold(first, |best, b| if distance(b) < distance(best) { b } else { best }))
}

/// The part of a face that `noz` covers, from 0 to 1, with `n_sf` pointing into the fluid.
fn exit_fraction(
    noz: &MovingNozzle,
    pose: &RigidPose,
    face_centroid: Vec3,
    n_sf: Vec3,
    extents: Vec3,
    axisymmetric: bool,
) -> f64 {
    let alpha = if axisymmetric {
        noz.face_area_fraction_axisym(pose, face_centroid, n_sf, extents[1])
    } else {
        noz.face_area_fraction(pose, face_centroid, n_sf, extents)
    };
    if alpha > 1.0 - 1e-12 {
        1.0
    } else if alpha > 1e-12 {
        alpha
    } else {
        0.0
    }
}

/// Largest covered part of a fluid face of solid cell `ijk`, and its exit area along the jet.
///
/// Reads only the mask and the geometry, so a halo cell gives the same on every rank.
fn cell_exit<M: StructuredMesh>(
    mesh: &M,
    mask: &SolidMask,
    noz: &MovingNozzle,
    pose: &RigidPose,
    ijk: [usize; 3],
    axisymmetric: bool,
) -> (f64, f64) {
    let c = mesh.idx_raw(ijk[0], ijk[1], ijk[2]);
    let cc = mesh.cell_centroid(c);
    let extents = cell_extents(mesh, c);
    let jet = noz.world_normal(pose);
    let (mut largest, mut area) = (0.0_f64, 0.0);
    for axis in 0..if mesh.dims()[2] > 1 { 3 } else { 2 } {
        for side in [1.0, -1.0] {
            // Below the axis of symmetry there is no fluid.
            if axisymmetric && axis == 1 && side < 0.0 && ijk[1] == mesh.n_ghost() {
                continue;
            }
            let mut next = ijk;
            next[axis] = if side > 0.0 { ijk[axis] + 1 } else { ijk[axis] - 1 };
            let nbr = mesh.idx_raw(next[0], next[1], next[2]);
            if mask.solid[nbr] {
                continue;
            }
            let cn = mesh.cell_centroid(nbr);
            let face = [0, 1, 2].map(|d| 0.5 * (cc[d] + cn[d]));
            let mut n_sf = [0.0; 3];
            n_sf[axis] = side;
            let alpha = exit_fraction(noz, pose, face, n_sf, extents, axisymmetric);
            let face_area = if axisymmetric {
                std::f64::consts::TAU * face[1] * extents[1 - axis]
            } else {
                extents[(axis + 1) % 3] * extents[(axis + 2) % 3]
            };
            largest = largest.max(alpha);
            area += alpha * face_area * (side * jet[axis]);
        }
    }
    (largest, area)
}

/// Rebuild `IbmGhostCells`, `MovingNozzleCells`, and `IbmMarkers` from current
/// `MovingBodies`, `MovingNozzles`, and `SolidMask`.
#[allow(clippy::too_many_arguments)]
fn rebuild_ghosts_nozzles_markers<M: StructuredMesh>(
    mesh: &M,
    mask: &SolidMask,
    bodies: &MovingBodies,
    nozzles: &MovingNozzles,
    n_markers: usize,
    axisymmetric: bool,
    time: f64,
    ghosts: &mut IbmGhostCells,
    noz_cells: &mut MovingNozzleCells,
    markers: &mut IbmMarkers,
) {
    ghosts.cells.clear();
    noz_cells.cells.clear();
    noz_cells.is_nozzle_cell.clear();
    noz_cells.is_nozzle_cell.resize(mesh.n_cells_total(), false);
    noz_cells.effective_area = 0.0;
    markers.markers.clear();

    if bodies.0.is_empty() {
        return;
    }

    let ng = mesh.n_ghost();
    let [ni, nj, nk] = mesh.dims();

    for k in 0..nk {
        let kr = k + ng;
        for j in 0..nj {
            let jr = j + ng;
            for i in 0..ni {
                let ir = i + ng;
                let c = mesh.idx_raw(ir, jr, kr);
                if !mask.solid[c] {
                    continue;
                }
                let mut has_fluid_nbr = !mask.solid[mesh.idx_raw(ir + 1, jr, kr)]
                    || !mask.solid[mesh.idx_raw(ir - 1, jr, kr)]
                    || !mask.solid[mesh.idx_raw(ir, jr + 1, kr)];
                // In axisymmetric (z, r) mode, jr == ng touches the symmetry axis r = 0;
                // the YLo ghost at jr - 1 lies at r < 0 and is not a fluid neighbor.
                if !(axisymmetric && j == 0) {
                    has_fluid_nbr |= !mask.solid[mesh.idx_raw(ir, jr - 1, kr)];
                }
                if nk > 1 {
                    has_fluid_nbr |= !mask.solid[mesh.idx_raw(ir, jr, kr + 1)]
                        || !mask.solid[mesh.idx_raw(ir, jr, kr - 1)];
                }
                if !has_fluid_nbr {
                    continue;
                }
                let cc = mesh.cell_centroid(c);
                let mut best_abs = f64::MAX;
                let mut best_signed = 0.0;
                let mut best_normal = [1.0, 0.0, 0.0];
                let mut best_body_id = 0u32;
                let mut best_wall = [0.0; 3];
                let mut best_pose = RigidPose::default();
                for b in &bodies.0 {
                    let s = b.signed_distance(cc);
                    if s.abs() < best_abs {
                        best_abs = s.abs();
                        best_signed = s;
                        best_normal = b.normal(cc);
                        best_body_id = b.id;
                        let foot = [
                            cc[0] - s * best_normal[0],
                            cc[1] - s * best_normal[1],
                            cc[2] - s * best_normal[2],
                        ];
                        best_wall = b.wall_velocity(foot);
                        best_pose = b.pose;
                    }
                }

                // Check if this solid ghost cell belongs to an active moving nozzle.
                let mut matched_nozzle: Option<(u32, Vec3, f64)> = None;
                for (nid, noz) in nozzles.0.iter().enumerate() {
                    if noz.body_id != best_body_id || !noz.is_active(time) {
                        continue;
                    }
                    let ijk = [ir, jr, kr];
                    let (alpha, area) = cell_exit(mesh, mask, noz, &best_pose, ijk, axisymmetric);
                    if alpha > 0.0 {
                        noz_cells.effective_area += area;
                        matched_nozzle = Some((nid as u32, noz.world_normal(&best_pose), alpha));
                        break;
                    }
                }

                let mut push_wall_ghost = true;
                if let Some((nid, ne, alpha)) = matched_nozzle {
                    noz_cells.cells.push((
                        c,
                        NozzleGhostInfo {
                            nozzle_id: nid,
                            body_id: best_body_id,
                            exhaust_normal: ne,
                            area_fraction: alpha,
                        },
                    ));
                    if alpha == 1.0 {
                        noz_cells.is_nozzle_cell[c] = true;
                        push_wall_ghost = false;
                    }
                }
                if push_wall_ghost {
                    let push = 2.0 * (-best_signed);
                    let image_point = [
                        cc[0] + push * best_normal[0],
                        cc[1] + push * best_normal[1],
                        cc[2] + push * best_normal[2],
                    ];
                    ghosts.cells.push((
                        c,
                        IbmGhostInfo {
                            cell_center: cc,
                            image_point,
                            normal: best_normal,
                            body_id: best_body_id,
                            wall_velocity: best_wall,
                        },
                    ));
                }
            }
        }
    }

    // Tag the halo cells that hold the nozzle state. Only the first layer touches owned fluid.
    if !nozzles.0.is_empty() {
        for kr in (if nk > 1 { ng - 1 } else { ng })..(if nk > 1 { ng + nk + 1 } else { ng + 1 }) {
            for jr in ng - 1..ng + nj + 1 {
                for ir in ng - 1..ng + ni + 1 {
                    let c = mesh.idx_raw(ir, jr, kr);
                    if mesh.is_local_cell(c) || !mask.solid[c] {
                        continue;
                    }
                    let Some(body) = nearest_body(bodies, mesh.cell_centroid(c)) else {
                        continue;
                    };
                    noz_cells.is_nozzle_cell[c] = nozzles
                        .0
                        .iter()
                        .filter(|noz| noz.body_id == body.id && noz.is_active(time))
                        .map(|noz| {
                            cell_exit(mesh, mask, noz, &body.pose, [ir, jr, kr], axisymmetric).0
                        })
                        .find(|&alpha| alpha > 0.0)
                        == Some(1.0);
                }
            }
        }
    }

    // Build analytic surface markers for each body.
    let z_lo = mesh.cell_centroid(mesh.idx_raw(ng, ng, ng))[2] - 0.5 * mesh.spacing(2, 0);
    let z_hi =
        mesh.cell_centroid(mesh.idx_raw(ng, ng, ng + nk - 1))[2] + 0.5 * mesh.spacing(2, nk - 1);
    let lz = z_hi - z_lo;
    let dz_slice = lz / nk as f64;
    for b in &bodies.0 {
        let local_markers = b.shape.generate_local_markers(n_markers, lz, z_lo - b.pose.position[2], nk);
        for (p_loc, n_loc, area) in local_markers {
            let pos = b.pose.local_to_world(p_loc);
            if axisymmetric && pos[1] < 0.0 {
                continue;
            }
            let nrm = b.pose.local_dir_to_world(n_loc);
            let wv = b.pose.wall_velocity(pos);
            let eff_area = if axisymmetric {
                let ds = area / dz_slice.max(1e-30);
                std::f64::consts::TAU * pos[1] * ds
            } else {
                area
            };
            markers.markers.push(IbmMarker {
                body_id: b.id,
                position: pos,
                normal: nrm,
                area: eff_area,
                wall_velocity: wv,
            });
        }
    }
}

/// The mirror of a moving body is no-slip, whatever the [`SolidWallVelocity`] resource says.
pub(crate) const MOVING_WALL_VELOCITY: SolidWallVelocity = SolidWallVelocity::NoSlip;

/// Write mirrored wall states into `IbmGhostCells`.
#[allow(clippy::too_many_arguments)]
fn write_wall_ghost_states<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: &SolidMask,
    ghosts: &IbmGhostCells,
    eos: &dyn Eos,
    wall_thermal: &SolidWallThermal,
    transport_ref: Option<&TransportModel>,
    visc_ref: Option<&Viscosity>,
    pr_val: Prandtl,
) {
    // Regular solid wall ghosts (no-slip moving wall mirror).
    for (idx, info) in &ghosts.cells {
        let Some(mut image) = sample_trilinear(mesh, state, mask, eos, info.image_point) else {
            continue;
        };
        image_at_wall_distance(mesh, state, mask, info, wall_thermal, &mut image);
        let uw = info.wall_velocity;
        let (rho_g, t_g) = match wall_thermal {
            SolidWallThermal::Adiabatic | SolidWallThermal::MovingAdiabatic => (image.rho, image.t),
            SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_) => {
                let t_wall = wall_thermal.wall_temperature(*idx).unwrap();
                assert!(
                    t_wall > 0.0 && t_wall.is_finite(),
                    "solid ghost cell {idx} wall temperature must be positive and finite, got {t_wall}"
                );
                let t_g = (2.0 * t_wall - image.t).max(0.1 * t_wall);
                let rho_g = image.rho * (image.t / t_g);
                (rho_g, t_g)
            }
            SolidWallThermal::RadiativeEquilibrium { emissivity, t_ambient } => {
                let emissivity = *emissivity;
                let t_ambient = *t_ambient;
                let dx = info.image_point[0] - info.cell_center[0];
                let dy = info.image_point[1] - info.cell_center[1];
                let dz = info.image_point[2] - info.cell_center[2];
                let dn_wall = 0.5 * (dx * dx + dy * dy + dz * dz).sqrt();
                let kappa = if dn_wall > 0.0 {
                    if let Some(tm) = transport_ref {
                        Some(tm.kappa(image.t, eos.cp(image.t)))
                    } else {
                        visc_ref.map(|v| {
                            thermal_conductivity_cp(v.mu(image.t), eos.cp(image.t), pr_val)
                        })
                    }
                } else {
                    None
                };
                let t_wall = match kappa {
                    Some(k) => solve_radiative_equilibrium_temperature(
                        image.t,
                        k,
                        dn_wall,
                        emissivity,
                        t_ambient,
                    ),
                    None => image.t,
                };
                let t_g = (2.0 * t_wall - image.t).max(0.1 * t_wall);
                let rho_g = image.rho * (image.t / t_g);
                (rho_g, t_g)
            }
        };
        let mirrored = PrimVar::new(
            rho_g,
            2.0 * uw[0] - image.u,
            2.0 * uw[1] - image.v,
            2.0 * uw[2] - image.w,
            image.p,
            t_g,
        );
        state.u[*idx] = eos.prim_to_cons(&mirrored);
    }
}

/// Write moving nozzle exit states into fully covered `MovingNozzleCells`.
/// Partially covered rim cells (`area_fraction < 1.0`) retain their mirrored
/// wall ghost state so `apply_subcell_nozzle_flux_system` can blend
/// `alpha * F_nozzle + (1 - alpha) * F_wall` across the face in `PostFlux`.
fn write_nozzle_ghost_states(
    state: &mut CfdState,
    noz_cells: &MovingNozzleCells,
    bodies: &MovingBodies,
    nozzles: &MovingNozzles,
    eos: &dyn Eos,
    gas: &IdealGas,
) {
    // Moving nozzle exit ghost cells.
    if !noz_cells.cells.is_empty() {
        for &(idx, info) in &noz_cells.cells {
            if info.area_fraction < 1.0 {
                continue;
            }
            let noz = &nozzles.0[info.nozzle_id as usize];
            if let Some(body) = bodies.0.iter().find(|b| b.id == info.body_id) {
                let v_noz = noz.world_velocity(&body.pose);
                let n_world = noz.world_normal(&body.pose);
                state.u[idx] = noz.spec.world_cons(gas, eos, v_noz, n_world);
            }
        }
    }
}

/// Reconstruct a freshly cleared cell `c` from persistently-fluid neighbors
/// (`!mask.solid[n] && !prev_solid[n]`) using Galilean-invariant linear velocity
/// interpolation between `v_wall` and the neighbor mean, and zero-gradient
/// positive `(rho, p, T)`.
#[allow(clippy::too_many_arguments)]
fn reconstruct_fresh_cell<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    prev_solid: &[bool],
    bodies: &MovingBodies,
    eos: &dyn Eos,
    fallback: ConsVar,
    c: usize,
    ijk_raw: [usize; 3],
) -> ConsVar {
    let cc = mesh.cell_centroid(c);
    let ng = mesh.n_ghost();
    let [ni, nj, _nk] = mesh.dims();
    let [ir, jr, kr] = ijk_raw;

    // Nearest body for wall distance & velocity.
    let mut best_dist = f64::MAX;
    let mut best_normal = [1.0, 0.0, 0.0];
    let mut best_wall_v = [0.0; 3];
    for b in &bodies.0 {
        let s = b.signed_distance(cc);
        if s.abs() < best_dist {
            best_dist = s.abs();
            best_normal = b.normal(cc);
            let foot = [
                cc[0] - s * best_normal[0],
                cc[1] - s * best_normal[1],
                cc[2] - s * best_normal[2],
            ];
            best_wall_v = b.wall_velocity(foot);
        }
    }

    let h = mesh
        .spacing(0, ir.saturating_sub(ng).min(ni - 1))
        .min(mesh.spacing(1, jr.saturating_sub(ng).min(nj - 1)));

    // Helper: average primitives over a list of candidate neighbor indices.
    let avg_neighbors = |candidates: &[usize]| -> Option<PrimVar> {
        let mut acc = [0.0f64; 6];
        let mut count = 0.0f64;
        for &n in candidates {
            if mask.solid[n] || prev_solid[n] {
                continue;
            }
            let u = &state.u[n];
            if !u.rho.is_finite() || u.rho <= 0.0 {
                continue;
            }
            let p = eos.cons_to_prim(u);
            if !p.p.is_finite() || p.p <= 0.0 || !p.t.is_finite() || p.t <= 0.0 {
                continue;
            }
            acc[0] += p.rho;
            acc[1] += p.u;
            acc[2] += p.v;
            acc[3] += p.w;
            acc[4] += p.p;
            acc[5] += p.t;
            count += 1.0;
        }
        if count > 0.0 {
            let inv = 1.0 / count;
            Some(PrimVar::new(
                acc[0] * inv,
                acc[1] * inv,
                acc[2] * inv,
                acc[3] * inv,
                acc[4] * inv,
                acc[5] * inv,
            ))
        } else {
            None
        }
    };

    // 1. Try 6 face neighbors first.
    let face_nbrs = [
        mesh.idx_raw(ir + 1, jr, kr),
        mesh.idx_raw(ir - 1, jr, kr),
        mesh.idx_raw(ir, jr + 1, kr),
        mesh.idx_raw(ir, jr - 1, kr),
        mesh.idx_raw(ir, jr, kr + 1),
        mesh.idx_raw(ir, jr, kr - 1),
    ];
    let nbr_prim = avg_neighbors(&face_nbrs).or_else(|| {
        // 2. Fall back to 26-neighborhood.
        let mut all26 = Vec::with_capacity(26);
        for dk in -1isize..=1 {
            let kz = (kr as isize + dk) as usize;
            for dj in -1isize..=1 {
                let jy = (jr as isize + dj) as usize;
                for di in -1isize..=1 {
                    if di == 0 && dj == 0 && dk == 0 {
                        continue;
                    }
                    let ix = (ir as isize + di) as usize;
                    all26.push(mesh.idx_raw(ix, jy, kz));
                }
            }
        }
        avg_neighbors(&all26).or_else(|| {
            // 3. Fall back to trilinear probe along outward normal.
            let probe = [
                cc[0] + h * best_normal[0],
                cc[1] + h * best_normal[1],
                cc[2] + h * best_normal[2],
            ];
            sample_trilinear(mesh, state, mask, eos, probe)
        })
    });

    let Some(nbr) = nbr_prim else {
        return fallback;
    };

    // Galilean-invariant linear velocity interpolation between wall footprint and neighbor.
    // alpha = 0 at the wall, alpha = 1 at distance >= h from the wall.
    let alpha = (best_dist / h.max(1e-12)).clamp(0.0, 1.0);
    let u = (1.0 - alpha) * best_wall_v[0] + alpha * nbr.u;
    let v = (1.0 - alpha) * best_wall_v[1] + alpha * nbr.v;
    let w = (1.0 - alpha) * best_wall_v[2] + alpha * nbr.w;

    eos.prim_to_cons(&PrimVar::new(nbr.rho, u, v, w, nbr.p, nbr.t))
}

/// The raw indices of the halo cells across this rank's faces to other ranks, except
/// across a periodic boundary.
fn peer_face_cells<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend) -> Vec<[usize; 3]> {
    let (ng, dims) = (mesh.n_ghost(), mesh.dims());
    let mut cells = Vec::new();
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        let [first, last] = at_domain_edge(comm, a);
        let below = (!first).then_some(ng - 1);
        let above = (!last).then_some(ng + dims[a]);
        for outer in below.into_iter().chain(above) {
            for m in ng..ng + dims[b] {
                for n in ng..ng + dims[c] {
                    let mut ijk = [0; 3];
                    (ijk[a], ijk[b], ijk[c]) = (outer, m, n);
                    cells.push(ijk);
                }
            }
        }
    }
    cells
}

// ─── Scheduled systems ───────────────────────────────────────────────────────

/// `PostSetup` and `Setup`: take the gas of the run, also if it was replaced since.
///
/// The solver refuses an [`IdealGas`] that is another gas than the [`EosResource`]. Without one,
/// a calorically perfect [`EosResource`] gives the two constants.
///
/// # Panics
/// On every rank, if there is a nozzle and the gas is not calorically perfect.
fn read_gas(
    gas: Option<Res<IdealGas>>,
    eos: Res<EosResource>,
    nozzles: Res<MovingNozzles>,
    mut mstate: ResMut<MovingMaskState>,
) {
    mstate.gas = gas.as_deref().copied().or_else(|| {
        let perfect = eos.0.is_calorically_perfect();
        perfect.then(|| IdealGas { gamma: eos.0.gamma(300.0), r_gas: eos.0.r_gas() })
    });
    mstate.eos = Some(eos.0.clone());
    assert!(
        mstate.gas.is_some() || nozzles.0.is_empty(),
        "a MovingNozzle needs a calorically perfect gas, such as IdealGas: the state at its exit \
         follows from relations for constant specific heats"
    );
}

/// The setup set after [`ScheduleSetupSet::PostSetup`]. An initial condition is written in
/// `PostSetup` and would overwrite the cells in the bodies if its plugin came later.
#[derive(Clone, Copy, Debug)]
struct AfterInitialState;

impl ScheduleSet for AfterInitialState {
    fn to_index(&self) -> u32 {
        ScheduleSetupSet::PostSetup.to_index() + 1
    }
    fn name(&self) -> &'static str {
        "AfterInitialState"
    }
}

/// `PostSetup`: marks the cells in the bodies at `t = 0`, for initial conditions that ask.
fn mark_moving_bodies<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    mut bodies: ResMut<MovingBodies>,
) {
    bodies.0.iter_mut().for_each(|b| b.update(0.0));
    mark_solid(&*mesh, &reg, &comm, false, |x| bodies.0.iter().any(|b| b.signed_distance(x) < 0.0));
}

/// [`AfterInitialState`] (one-shot, phase 1): advance bodies to `t = 0`, initialize
/// `SolidMask`, and halo-exchange the initial mask and state across ranks.
fn init_moving_mask_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    mut bodies: ResMut<MovingBodies>,
    mut mstate: ResMut<MovingMaskState>,
) {
    for b in &mut bodies.0 {
        b.update(0.0);
    }
    {
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        let [ni, nj, nk] = mesh.dims();
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let cc = mesh.cell_centroid(c);
                    let inside = bodies.0.iter().any(|b| b.signed_distance(cc) < 0.0);
                    mask.solid[c] = inside;
                    if inside {
                        state.u[c] = mstate.stagnant_fallback;
                        state.rhs[c] = ConsVar::ZERO;
                    }
                }
            }
        }
    }
    halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    mstate.prev_solid = mask.solid.clone();
    mstate.initialized = true;
}

/// [`AfterInitialState`] (one-shot, phase 2): build initial ghosts and nozzle-cell lists,
/// and record `IbmBudget::initial_fluid`.
#[allow(clippy::too_many_arguments)]
fn init_moving_ghosts_budget_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    bodies: Res<MovingBodies>,
    nozzles: Res<MovingNozzles>,
    mut ghosts: ResMut<IbmGhostCells>,
    mut noz_cells: ResMut<MovingNozzleCells>,
    mut budget: ResMut<IbmBudget>,
    mstate: Res<MovingMaskState>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mut dummy_markers = IbmMarkers::default();
    rebuild_ghosts_nozzles_markers(
        &*mesh,
        &mask,
        &bodies,
        &nozzles,
        mstate.n_markers,
        mstate.axisymmetric,
        0.0,
        &mut ghosts,
        &mut noz_cells,
        &mut dummy_markers,
    );
    let q0 = fluid_inventory(&*mesh, &state, &mask);
    budget.initial_fluid = q0;
    budget.current_fluid = q0;
}

/// Rebuild analytic surface markers for all moving bodies (called in [`AfterInitialState`]
/// and on `RkStage::First` in `PreFlux`).
fn rebuild_moving_markers_system<M: StructuredMesh>(
    mesh: Res<M>,
    comm: Res<CommResource>,
    sstate: Option<Res<SolverState>>,
    bodies: Res<MovingBodies>,
    mstate: Res<MovingMaskState>,
    mut span: Local<Option<Span>>,
    mut markers: ResMut<IbmMarkers>,
) {
    if let Some(ss) = sstate.as_deref() {
        if ss.rk_stage != RkStage::First {
            return;
        }
    }
    markers.markers.clear();
    if bodies.0.is_empty() {
        return;
    }
    let Span { lo: z_lo, hi: z_hi, cells: nk } =
        *span.get_or_insert_with(|| Span::of_z(&*mesh, &*comm.0));
    let lz = z_hi - z_lo;
    let dz_slice = lz / nk as f64;
    for b in &bodies.0 {
        let local_markers = b.shape.generate_local_markers(mstate.n_markers, lz, z_lo - b.pose.position[2], nk);
        for (p_loc, n_loc, area) in local_markers {
            let pos = b.pose.local_to_world(p_loc);
            if mstate.axisymmetric && pos[1] < 0.0 {
                continue;
            }
            let nrm = b.pose.local_dir_to_world(n_loc);
            let wv = b.pose.wall_velocity(pos);
            let eff_area = if mstate.axisymmetric {
                let ds = area / dz_slice.max(1e-30);
                std::f64::consts::TAU * pos[1] * ds
            } else {
                area
            };
            markers.markers.push(IbmMarker {
                body_id: b.id,
                position: pos,
                normal: nrm,
                area: eff_area,
                wall_velocity: wv,
            });
        }
    }
}

/// `PreHalo`, after the time step: once per full step (`RkStage::First`, `step > 0`), advance rigid-body
/// poses to `sstate.time`, update `SolidMask` on owned cells, and record freshly
/// covered / freshly cleared transitions. Fresh-cell reconstruction runs in
/// `PreFlux` after `Halo` + `Boundary` so cross-rank neighbors are up to date.
/// At step 0 it only repairs what an initial condition written after the
/// `PostSetup` systems left behind.
#[allow(clippy::too_many_arguments)]
fn advance_moving_bodies_setup<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    sstate: Res<SolverState>,
    mut bodies: ResMut<MovingBodies>,
    mut budget: ResMut<IbmBudget>,
    mut mstate: ResMut<MovingMaskState>,
) {
    if sstate.rk_stage != RkStage::First || !mstate.initialized {
        return;
    }
    if sstate.step == 0 {
        let mask = reg.expect::<SolidMask>("SolidMask not registered");
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        for c in (0..mask.solid.len()).filter(|&c| mask.solid[c]) {
            if !cons_admissible(&state.u[c]) {
                state.u[c] = mstate.stagnant_fallback;
            }
        }
        budget.initial_fluid = fluid_inventory(&*mesh, &state, &mask);
        return;
    }

    for b in &mut bodies.0 {
        b.update(sstate.time);
    }

    let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    mstate.prev_solid.resize(mask.solid.len(), false);
    mstate.prev_solid.copy_from_slice(&mask.solid);
    mstate.step_covered.clear();
    mstate.step_fresh.clear();

    let ng = mesh.n_ghost();
    let [ni, nj, nk] = mesh.dims();
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let ijk_raw = [i + ng, j + ng, k + ng];
                let cc = mesh.cell_centroid(c);
                let inside = bodies.0.iter().any(|b| b.signed_distance(cc) < 0.0);
                let was = mask.solid[c];
                if inside && !was {
                    let vol = mesh.cell_volume(c);
                    let u_old = state.u[c];
                    budget.covered_removed += u_old * vol;
                    budget.n_covered_total += 1;
                    mask.solid[c] = true;
                    mstate.step_covered.push((c, ijk_raw, u_old, vol));
                    state.u[c] = mstate.stagnant_fallback;
                    state.rhs[c] = ConsVar::ZERO;
                } else if !inside && was {
                    let vol = mesh.cell_volume(c);
                    mask.solid[c] = false;
                    mstate.step_fresh.push((c, ijk_raw, vol));
                    state.rhs[c] = ConsVar::ZERO;
                }
            }
        }
    }
}

/// `PreHalo`: gives every halo cell its owner's solid flag, after the bodies have moved.
fn fill_seam_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    mut fill: Local<SeamFill>,
) {
    let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
    fill.fill(&*mesh, &mut *mask, &*comm.0);
}

/// `PreFlux` (phase 1): on `RkStage::First`, reconstruct freshly cleared cells
/// from persistently-fluid neighbors and optionally apply conservative redistribution.
#[allow(clippy::too_many_arguments)]
fn reconstruct_fresh_cells_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    sstate: Res<SolverState>,
    eos: Res<EosResource>,
    bodies: Res<MovingBodies>,
    mut budget: ResMut<IbmBudget>,
    mut mstate: ResMut<MovingMaskState>,
) {
    if sstate.rk_stage != RkStage::First || sstate.step == 0 {
        return;
    }
    let eos_ref: &dyn Eos = &*eos.0;
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");

    let mut q_cov_step = ConsVar::ZERO;
    for &(_, _, u_old, vol) in &mstate.step_covered {
        q_cov_step += u_old * vol;
    }

    let mut fresh_vals = Vec::with_capacity(mstate.step_fresh.len());
    for &(c, ijk_raw, vol) in &mstate.step_fresh {
        let u_new = reconstruct_fresh_cell(
            &*mesh,
            &state,
            &mask,
            &mstate.prev_solid,
            &bodies,
            eos_ref,
            mstate.ambient_fallback,
            c,
            ijk_raw,
        );
        fresh_vals.push((c, u_new, vol));
    }
    let mut q_fresh_step = ConsVar::ZERO;
    for &(c, u_new, vol) in &fresh_vals {
        state.u[c] = u_new;
        q_fresh_step += u_new * vol;
        budget.fresh_added += u_new * vol;
        budget.n_fresh_total += 1;
    }

    if mstate.policy == FreshCellPolicy::ConservativeRedistribute {
        let sum = |v: f64| comm.0.all_reduce_sum_f64(v);
        let mine = q_cov_step - q_fresh_step;
        let delta = ConsVar {
            rho: sum(mine.rho),
            rho_u: sum(mine.rho_u),
            rho_v: sum(mine.rho_v),
            rho_w: sum(mine.rho_w),
            rho_e: sum(mine.rho_e),
        };

        let mut donors: Vec<usize> = Vec::new();
        let collect_nbrs = |ijk_raw: [usize; 3], out: &mut Vec<usize>| {
            let [ir, jr, kr] = ijk_raw;
            let nbrs = [
                mesh.idx_raw(ir + 1, jr, kr),
                mesh.idx_raw(ir - 1, jr, kr),
                mesh.idx_raw(ir, jr + 1, kr),
                mesh.idx_raw(ir, jr - 1, kr),
                mesh.idx_raw(ir, jr, kr + 1),
                mesh.idx_raw(ir, jr, kr - 1),
            ];
            for n in nbrs {
                if mesh.is_local_cell(n) && !mask.solid[n] && !mstate.prev_solid[n] {
                    out.push(n);
                }
            }
        };
        for &(_, ijk_raw, _, _) in &mstate.step_covered {
            collect_nbrs(ijk_raw, &mut donors);
        }
        for &(_, ijk_raw, _) in &mstate.step_fresh {
            collect_nbrs(ijk_raw, &mut donors);
        }
        for ijk_raw in peer_face_cells(&*mesh, &*comm.0) {
            let c = mesh.idx_raw(ijk_raw[0], ijk_raw[1], ijk_raw[2]);
            if mask.solid[c] != mstate.prev_solid[c] {
                collect_nbrs(ijk_raw, &mut donors);
            }
        }
        donors.sort_unstable();
        donors.dedup();

        let v_tot = sum(donors.iter().map(|&n| mesh.cell_volume(n)).sum());
        if v_tot > 0.0 {
            let du = delta * (1.0 / v_tot);
            let mut theta = 1.0_f64;
            for &n in &donors {
                let u0 = state.u[n];
                let p0 = eos_ref.pressure(&u0);
                while theta > 1e-6 {
                    let cand = u0 + du * theta;
                    let pc = eos_ref.pressure(&cand);
                    if cand.rho >= 0.2 * u0.rho && pc >= 0.2 * p0 && pc.is_finite() {
                        break;
                    }
                    theta *= 0.5;
                }
                if theta <= 1e-6 {
                    theta = 0.0;
                    break;
                }
            }
            let theta = comm.0.all_reduce_min_f64(theta);
            if theta > 0.0 {
                let du_scaled = du * theta;
                for &n in &donors {
                    state.u[n] += du_scaled;
                    budget.redistributed += du_scaled * mesh.cell_volume(n);
                }
            }
        }
    }

    mstate.step_covered.clear();
    mstate.step_fresh.clear();
}

/// `PreFlux`: on `RkStage::First`, rebuild the ghost and nozzle cell lists.
#[allow(clippy::too_many_arguments)]
fn rebuild_moving_ghosts_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    sstate: Res<SolverState>,
    bodies: Res<MovingBodies>,
    nozzles: Res<MovingNozzles>,
    mstate: Res<MovingMaskState>,
    mut ghosts: ResMut<IbmGhostCells>,
    mut noz_cells: ResMut<MovingNozzleCells>,
) {
    if sstate.rk_stage != RkStage::First || sstate.step == 0 {
        return;
    }
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut dummy_markers = IbmMarkers::default();
    rebuild_ghosts_nozzles_markers(
        &*mesh,
        &mask,
        &bodies,
        &nozzles,
        mstate.n_markers,
        mstate.axisymmetric,
        sstate.time,
        &mut ghosts,
        &mut noz_cells,
        &mut dummy_markers,
    );
}

/// `PreFlux` (phase 2a) / [`AfterInitialState`]: write mirrored wall states every substage.
#[allow(clippy::too_many_arguments)]
fn apply_moving_wall_ghosts_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    ghosts: Res<IbmGhostCells>,
    mstate: Res<MovingMaskState>,
    wall_thermal: Option<Res<SolidWallThermal>>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    pr: Option<Res<Prandtl>>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let wt = wall_thermal.as_deref().unwrap_or(&mstate.wall_thermal);
    let pr_val = pr.as_deref().copied().unwrap_or(Prandtl::AIR);
    write_wall_ghost_states(
        &*mesh,
        &mut state,
        &mask,
        &ghosts,
        &*eos.0,
        wt,
        transport.as_deref(),
        visc.as_deref(),
        pr_val,
    );
}

/// `PreFlux` (phase 2b) / [`AfterInitialState`]: write moving-nozzle exit states every
/// substage, then run `halo_exchange_forward_all` for exact MPI invariance.
#[allow(clippy::too_many_arguments)]
fn apply_moving_nozzles_and_halo_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    bodies: Res<MovingBodies>,
    nozzles: Res<MovingNozzles>,
    noz_cells: Res<MovingNozzleCells>,
    mstate: Res<MovingMaskState>,
) {
    if let Some(gas) = &mstate.gas {
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        write_nozzle_ghost_states(
            &mut state,
            &noz_cells,
            &bodies,
            &nozzles,
            &*eos.0,
            gas,
        );
    }
    halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);
}

/// How long the outside pressure may exceed the limit of a supersonic exit, in units of the
/// time in which the exhaust crosses the exit. The peak when a jet starts lasts up to 7.
const SHOCK_ENTRY_CROSSINGS: f64 = 10.0;

/// `PostFlux`: give each face next to a nozzle its area-weighted nozzle and wall flux.
///
/// A face of which the nozzle covers `alpha` gets `alpha * F_nozzle + (1 - alpha) * F_wall`.
/// `F_nozzle` is the flux of the exit state itself (see [`NozzleStateSpec::evaluate_against`]),
/// not of a Riemann problem with the gas outside. `Flux` used the ghost state on the whole
/// face: the mirrored wall in a cell that the nozzle covers in part, the nozzle in a cell with
/// a face it covers in full. There `F_wall` is the flux against the mirror of the fluid cell.
/// The result does not depend on the MPI decomposition.
///
/// [`NozzleStateSpec::evaluate_against`]: crate::moving_nozzle::NozzleStateSpec::evaluate_against
#[allow(clippy::too_many_arguments)]
fn apply_subcell_nozzle_flux_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    sstate: Res<SolverState>,
    slopes: Option<Res<MusclSlopes>>,
    bodies: Res<MovingBodies>,
    nozzles: Res<MovingNozzles>,
    mstate: Res<MovingMaskState>,
    mut noz_cells: ResMut<MovingNozzleCells>,
) {
    noz_cells.substep_nozzle_rate = ConsVar::ZERO;
    noz_cells.substep_wall_rate = ConsVar::ZERO;
    let (false, Some(nozzle_gas)) = (nozzles.0.is_empty(), &mstate.gas) else {
        return;
    };

    let sealed = reg.get::<SealedBodyWalls>();
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos_ref: &dyn Eos = &*eos.0;
    let flux_ref: &dyn RiemannFlux = &*flux.0;
    let slopes_slice = slopes
        .as_deref()
        .map(|s| s.0.as_slice())
        .filter(|s| !s.is_empty());

    let mut noz_rate = ConsVar::ZERO;
    let mut wall_rate = ConsVar::ZERO;
    // The highest outside pressure over its limit, and the time the exhaust takes to cross.
    let mut above = (0.0_f64, 0.0);

    mesh.for_each_face(&mut |f| {
        let owner_solid = mask.solid[f.owner];
        if f.patch.is_some() || owner_solid == mask.solid[f.other] {
            return;
        }
        // `out` is the sign of the face normal seen from the solid.
        let (fluid, solid, out) = if owner_solid {
            (f.other, f.owner, 1.0)
        } else {
            (f.owner, f.other, -1.0)
        };
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 || !mesh.is_local_cell(fluid) {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let Some(body) = nearest_body(&bodies, mesh.cell_centroid(solid)) else {
            return;
        };
        let n_sf = nhat.map(|n| n * out);
        let extents = cell_extents(&*mesh, f.owner);
        let (alpha, noz) = nozzles
            .0
            .iter()
            .filter(|noz| noz.body_id == body.id && noz.is_active(sstate.time))
            .map(|noz| {
                let axi = mstate.axisymmetric;
                (exit_fraction(noz, &body.pose, f.centroid, n_sf, extents, axi), Some(noz))
            })
            .find(|(alpha, _)| *alpha > 0.0)
            .unwrap_or((0.0, None));
        let ghost_is_nozzle = noz_cells.is_nozzle_cell[solid];
        if noz.is_none() && !ghost_is_nozzle {
            return;
        }

        let (u_l, u_r) = if let Some(sl) = slopes_slice {
            muscl_face_states(&*mesh, &state.u, sl, Some(&*mask), f)
        } else {
            (state.u[f.owner], state.u[f.other])
        };
        let used = match sealed.as_deref() {
            Some(w) if w.seals(solid) => {
                let gas = &state.u[fluid];
                w.flux(flux_ref, eos_ref, gas, solid, MOVING_WALL_VELOCITY, nhat, !owner_solid)
            }
            _ => flux_ref.flux_normal(&u_l, &u_r, eos_ref, nhat),
        };
        let near = eos_ref.cons_to_prim(if owner_solid { &u_r } else { &u_l });
        let fn_wall = if ghost_is_nozzle {
            let v_wall = body.wall_velocity(f.centroid);
            let mut mirror = near;
            mirror.u = 2.0 * v_wall[0] - near.u;
            mirror.v = 2.0 * v_wall[1] - near.v;
            mirror.w = 2.0 * v_wall[2] - near.w;
            let mirror = eos_ref.prim_to_cons(&mirror);
            if owner_solid {
                flux_ref.flux_normal(&mirror, &u_r, eos_ref, nhat)
            } else {
                flux_ref.flux_normal(&u_l, &mirror, eos_ref, nhat)
            }
        } else {
            used
        };
        let fn_noz = noz.map_or(ConsVar::ZERO, |noz| {
            let v_noz = noz.world_velocity(&body.pose);
            let n_noz = noz.world_normal(&body.pose);
            let limit = noz.spec.highest_outside_pressure(nozzle_gas);
            if near.p / limit > above.0 {
                let speed = noz.spec.evaluate(nozzle_gas).3;
                above = (near.p / limit, 2.0 * noz.exit_radius / speed);
            }
            let exit = noz.spec.world_cons_against(nozzle_gas, eos_ref, v_noz, n_noz, near.p);
            let (axis, sign) = axis_and_sign(&nhat);
            physical_flux(&exit, eos_ref, axis) * sign
        });
        let change = fn_noz * alpha + fn_wall * (1.0 - alpha) - used;
        state.rhs[fluid] += change * (out * area / mesh.cell_volume(fluid));
        noz_rate += fn_noz * (alpha * out * area);
        wall_rate += (change - fn_noz * alpha) * (out * area);
    });

    if sstate.rk_stage == RkStage::First {
        let (ratio, crossing_time) = above;
        noz_cells.time_above_limit += sstate.dt;
        if ratio <= 1.0 {
            noz_cells.time_above_limit = 0.0;
        } else if noz_cells.time_above_limit > SHOCK_ENTRY_CROSSINGS * crossing_time
            && !noz_cells.outside_pressure_too_high
        {
            noz_cells.outside_pressure_too_high = true;
            eprintln!(
                "MovingNozzle: at t = {:.4e} s the gas outside a supersonic exit has {ratio:.2} times \
                 the pressure at which a shock enters the nozzle. The nozzle keeps blowing at full \
                 strength, so results are not valid while this lasts. A long start-up peak in a \
                 narrow channel can cause this too.",
                sstate.time
            );
        }
    }
    noz_cells.substep_nozzle_rate = noz_rate;
    noz_cells.substep_wall_rate = wall_rate;
}

/// `PostFlux`: integrate exact discrete inviscid fluxes across outer domain
/// boundaries, IBM solid walls, and moving nozzle exit planes, weighted by the
/// integrator's exact stage weight (`1.0` for Euler; `1/6, 1/6, 2/3` for TVD-RK3).
#[allow(clippy::too_many_arguments)]
fn accumulate_inviscid_budget_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    integ: Res<TimeIntegratorResource>,
    sstate: Res<SolverState>,
    slopes: Option<Res<MusclSlopes>>,
    noz_cells: Res<MovingNozzleCells>,
    mstate: Res<MovingMaskState>,
    mut budget: ResMut<IbmBudget>,
) {
    let stage_weight = match integ.integrator().n_substeps() {
        1 => 1.0,
        3 => match sstate.rk_stage {
            RkStage::First => 1.0 / 6.0,
            RkStage::Second => 1.0 / 6.0,
            RkStage::Third => 2.0 / 3.0,
        },
        _ => return,
    };
    let w_dt = stage_weight * sstate.dt;
    if w_dt == 0.0 {
        return;
    }

    let sealed = reg.get::<SealedBodyWalls>();
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let eos_ref: &dyn Eos = &*eos.0;
    let flux_ref: &dyn RiemannFlux = &*flux.0;
    let slopes_slice = slopes
        .as_deref()
        .map(|s| s.0.as_slice())
        .filter(|s| !s.is_empty());

    // 1. Exact inviscid flux accounting over all boundary/wall/nozzle faces.
    mesh.for_each_face(&mut |f| {
        let owner_solid = mask.solid[f.owner];
        let other_solid = mask.solid[f.other];
        let is_dom_bc = f.patch.is_some();

        // Interior fluid<->fluid faces cancel identically; solid<->solid faces are zeroed.
        if !is_dom_bc && (owner_solid == other_solid) {
            return;
        }
        if is_dom_bc && owner_solid {
            return;
        }

        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];

        let (u_l, u_r) = if let Some(sl) = slopes_slice {
            muscl_face_states(&*mesh, &state.u, sl, Some(&*mask), f)
        } else {
            (state.u[f.owner], state.u[f.other])
        };

        let wall = if owner_solid { f.owner } else { f.other };
        let gas = if owner_solid { f.other } else { f.owner };
        let fn_ = match sealed.as_deref() {
            Some(w) if w.seals(wall) => {
                let gas = &state.u[gas];
                w.flux(flux_ref, eos_ref, gas, wall, MOVING_WALL_VELOCITY, nhat, !owner_solid)
            }
            _ => flux_ref.flux_normal(&u_l, &u_r, eos_ref, nhat),
        };
        let contrib = fn_ * (area * w_dt);

        if is_dom_bc {
            budget.domain_boundary_flux -= contrib;
        } else if !owner_solid && other_solid {
            budget.ibm_wall_flux -= contrib;
        } else if owner_solid && !other_solid && mesh.is_local_cell(f.other) {
            budget.ibm_wall_flux += contrib;
        }
    });

    // Move the nozzle's share from the wall, as `apply_subcell_nozzle_flux_system` split it.
    budget.nozzle_flux += noz_cells.substep_nozzle_rate * w_dt;
    budget.ibm_wall_flux += noz_cells.substep_wall_rate * w_dt;

    // 2. Axisymmetric radial-momentum hoop-pressure volumetric source: +(p / r) * V_c * w_dt.
    if mstate.axisymmetric {
        // Summed apart from the running total, to which each cell would add a rounding error.
        let mut hoop = 0.0;
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) || mask.solid[c] {
                continue;
            }
            let u = state.u[c];
            if u.rho <= 0.0 || !u.rho.is_finite() {
                continue;
            }
            let r = mesh.cell_centroid(c)[1];
            if r > 0.0 {
                hoop += (eos_ref.pressure(&u) / r) * mesh.cell_volume(c);
            }
        }
        budget.hoop_source.rho_v += hoop * w_dt;
    }
}

/// `PostFlux`: what the viscous operator used in this stage besides the state. A system of its
/// own because of the scheduler's limit of ten parameters.
fn read_viscous_inputs(
    transport: Option<Res<TransportModel>>,
    walls: Option<Res<WallFaceTemperatures>>,
    wall_thermal: Option<Res<SolidWallThermal>>,
    config: Res<SolverConfig>,
    mut mstate: ResMut<MovingMaskState>,
) {
    if !config.viscous {
        return;
    }
    if let Some(wall_thermal) = wall_thermal.as_deref() {
        mstate.wall_thermal.clone_from(wall_thermal);
    }
    mstate.transport = transport.as_deref().copied();
    mstate.wall_temperatures.clear();
    if let Some(walls) = walls.as_deref() {
        mstate.wall_temperatures.extend(walls.applied());
    }
}

/// `PostFlux`: integrate exact discrete viscous fluxes across outer domain
/// boundaries, IBM solid walls, and moving nozzle exit planes when `config.viscous`
/// is enabled.
#[allow(clippy::too_many_arguments)]
fn accumulate_viscous_budget_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    integ: Res<TimeIntegratorResource>,
    sstate: Res<SolverState>,
    config: Res<SolverConfig>,
    visc: Option<Res<Viscosity>>,
    prandtl: Option<Res<Prandtl>>,
    noz_cells: Res<MovingNozzleCells>,
    mstate: Res<MovingMaskState>,
    mut budget: ResMut<IbmBudget>,
) {
    if !config.viscous {
        return;
    }
    let Some(visc) = visc.as_deref() else {
        return;
    };
    let stage_weight = match integ.integrator().n_substeps() {
        1 => 1.0,
        3 => match sstate.rk_stage {
            RkStage::First => 1.0 / 6.0,
            RkStage::Second => 1.0 / 6.0,
            RkStage::Third => 2.0 / 3.0,
        },
        _ => return,
    };
    let w_dt = stage_weight * sstate.dt;
    if w_dt == 0.0 {
        return;
    }

    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let pr = prandtl.as_deref().copied().unwrap_or_default();
    let st = &mstate.wall_thermal;
    let gas: &dyn Eos = match (&mstate.gas, mstate.eos.as_deref()) {
        (Some(gas), _) => gas,
        (None, Some(eos)) => eos,
        (None, None) => return,
    };
    let mut cells = viscous_cell_states_pr(&*mesh, &state.u, Some(&mask), gas, visc, pr);
    if let Some(model) = mstate.transport {
        for (cell, u) in cells.iter_mut().zip(&state.u) {
            (cell.mu, cell.kappa) = model.eval(cell.t, gas.cp_state(u));
        }
    }
    let model = mstate.transport.unwrap_or(TransportModel::from_resources(*visc, pr));
    // The state behind a face as the viscous operator has it.
    let neighbour = |cs: &ViscousCellState, c: usize, solid: bool, h: f64, width: f64| {
        let mut nb = viscous_neighbour_thermal_at_stretched(cs, &cells[c], solid, c, st, h, width);
        if let Some(t_wall) = solid.then(|| st.wall_temperature(c)).flatten() {
            (nb.mu, nb.kappa) = model.eval(t_wall, gas.cp(t_wall));
        }
        nb
    };

    mesh.for_each_face(&mut |f| {
        let owner_solid = mask.solid[f.owner];
        let other_solid = mask.solid[f.other];
        let is_dom_bc = f.patch.is_some();

        if !is_dom_bc && (owner_solid == other_solid) {
            return;
        }
        if is_dom_bc && owner_solid {
            return;
        }

        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let axis = if an[0].abs() >= an[1].abs() && an[0].abs() >= an[2].abs() {
            0usize
        } else if an[1].abs() >= an[2].abs() {
            1usize
        } else {
            2usize
        };
        let sign = if an[axis] >= 0.0 { 1.0 } else { -1.0 };
        let c_own = mesh.cell_centroid(f.owner);
        let c_oth = mesh.cell_centroid(f.other);
        let h = (c_oth[axis] - c_own[axis]).abs().max(1e-15);

        if is_dom_bc || (!owner_solid && other_solid) {
            let cs = &cells[f.owner];
            let width = 2.0 * (f.centroid[axis] - c_own[axis]).abs();
            let mut nb = neighbour(cs, f.other, other_solid, h, width);
            if let Some(&t_wall) = mstate.wall_temperatures.get(&(f.owner, f.other)) {
                let at_wall = model.eval(t_wall, gas.cp(t_wall));
                apply_wall_temperature(&mut nb, cs.t, t_wall, h, width, at_wall);
            }
            let vf = if sign > 0.0 {
                viscous_face_flux(axis, cs, &nb, h)
            } else {
                viscous_face_flux(axis, &nb, cs, h)
            };
            let v_contrib = ConsVar::new(
                0.0,
                sign * vf.stress[0] * area * w_dt,
                sign * vf.stress[1] * area * w_dt,
                sign * vf.stress[2] * area * w_dt,
                sign * vf.energy * area * w_dt,
            );
            if is_dom_bc {
                budget.domain_boundary_flux += v_contrib;
            } else if noz_cells
                .is_nozzle_cell
                .get(f.other)
                .copied()
                .unwrap_or(false)
            {
                budget.nozzle_flux += v_contrib;
            } else {
                budget.ibm_wall_flux += v_contrib;
            }
        } else if owner_solid && !other_solid && mesh.is_local_cell(f.other) {
            let cs = &cells[f.other];
            let width = 2.0 * (c_oth[axis] - f.centroid[axis]).abs();
            let nb = neighbour(cs, f.owner, true, h, width);
            let vf = if sign > 0.0 {
                viscous_face_flux(axis, &nb, cs, h)
            } else {
                viscous_face_flux(axis, cs, &nb, h)
            };
            let v_contrib = ConsVar::new(
                0.0,
                -sign * vf.stress[0] * area * w_dt,
                -sign * vf.stress[1] * area * w_dt,
                -sign * vf.stress[2] * area * w_dt,
                -sign * vf.energy * area * w_dt,
            );
            if noz_cells
                .is_nozzle_cell
                .get(f.owner)
                .copied()
                .unwrap_or(false)
            {
                budget.nozzle_flux += v_contrib;
            } else {
                budget.ibm_wall_flux += v_contrib;
            }
        }
    });
}

/// `PostFlux`: zero solid cells' RHS so they hold their mirrored/nozzle state.
fn zero_moving_solid_rhs(reg: Res<FieldRegistry>) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mask.solid.len() {
        if mask.solid[c] {
            state.rhs[c] = ConsVar::ZERO;
        }
    }
}

/// `Output`, on every completed step: refreshes the halo states the forces read.
fn fill_seam_ghosts_after_step<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    sstate: Res<SolverState>,
    mut fill: Local<SeamFill>,
) {
    if sstate.rk_stage == RkStage::First {
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        fill.fill(&*mesh, &mut *state, &*comm.0);
    }
}

/// `Output`: refresh `WallForce` on every completed step.
#[allow(clippy::too_many_arguments)]
fn moving_wall_force_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    visc: Option<Res<Viscosity>>,
    sides: Option<Res<BoundaryRegistry>>,
    sstate: Res<SolverState>,
    force: ResMut<WallForce>,
) {
    if sstate.rk_stage == RkStage::First {
        wall_force_system(mesh, reg, comm, eos, visc, sides, force);
    }
}

/// `Output`: refresh `IbmBudget::current_fluid` on every completed step.
fn moving_budget_output_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    sstate: Res<SolverState>,
    mut budget: ResMut<IbmBudget>,
) {
    if sstate.rk_stage == RkStage::First {
        let mask = reg.expect::<SolidMask>("SolidMask not registered");
        let state = reg.expect::<CfdState>("CfdState not registered");
        budget.current_fluid = fluid_inventory(&*mesh, &state, &mask);
    }
}

/// `Output`: refresh `MarkerForce` on every completed step.
#[allow(clippy::too_many_arguments)]
fn moving_marker_force_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    visc: Option<Res<Viscosity>>,
    sides: Option<Res<BoundaryRegistry>>,
    sstate: Res<SolverState>,
    markers: Res<IbmMarkers>,
    mut force: ResMut<MarkerForce>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let comm = &*comm.0;

    // The first cell of the whole mesh.
    let [at_lo, _] = at_domain_edge(comm, 0);
    let dx = comm.all_reduce_min_f64(if at_lo { mesh.spacing(0, 0) } else { f64::INFINITY });
    let sample = TractionSample {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        eos: &*eos.0,
        sample_offset: dx,
        visc: visc.as_deref().copied().unwrap_or(Viscosity::Constant(0.0)),
        wraps: wrapped_axes(&*mesh, sides.as_deref()),
    };
    update_marker_force(sample, comm, &markers, &mut force);
}

// ─── Plugin ──────────────────────────────────────────────────────────────────

/// Generic prescribed-motion rigid-body IBM + moving-nozzle plugin for any
/// [`StructuredMesh`] (defaults to [`UniformMesh`]; also supports
/// `field_efvm_axisym::AxisymmetricMesh` via [`MovingBodyIbmPlugin::for_mesh`] +
/// [`MovingBodyIbmPlugin::with_axisymmetric`]).
///
/// Replaces [`GhostCellIbmPlugin`](crate::GhostCellIbmPlugin) +
/// [`CylinderIbmPlugin`](crate::CylinderIbmPlugin) / [`SphereIbmPlugin`](crate::SphereIbmPlugin)
/// for moving-body and moving-nozzle problems. It can be added before or after the flux
/// plugin: fresh cells, wall cells and nozzle cells are written in `PreFlux`, and second-order
/// slopes are computed in `Flux`.
///
/// Nozzles blow the gas of the run, which must then be calorically perfect; the plugin panics
/// at setup if it is not. Bodies without a nozzle take any gas.
///
/// A run on several ranks panics on all of them, at setup or at the step where the
/// motion first needs it, if a wall cell's image point lies past its rank's halo (see
/// [`GhostCellIbmPluginFor`](crate::GhostCellIbmPluginFor)).
pub struct MovingBodyIbmPlugin<M: StructuredMesh = UniformMesh> {
    bodies: Vec<MovingRigidBody>,
    nozzles: Vec<MovingNozzle>,
    ambient_fallback: ConsVar,
    policy: FreshCellPolicy,
    wall_thermal: SolidWallThermal,
    n_markers: usize,
    axisymmetric: bool,
    _mesh: PhantomData<fn() -> M>,
}

impl MovingBodyIbmPlugin<UniformMesh> {
    /// Create a moving-body IBM plugin on [`UniformMesh`] with the given rigid
    /// bodies and ambient fallback state (used only if a freshly cleared cell
    /// has zero fluid neighbors).
    pub fn new(bodies: Vec<MovingRigidBody>, ambient_fallback: ConsVar) -> Self {
        Self::for_mesh(bodies, ambient_fallback)
    }
}

impl<M: StructuredMesh> MovingBodyIbmPlugin<M> {
    /// Create a moving-body IBM plugin for any [`StructuredMesh`] `M` (for
    /// example `field_efvm_axisym::AxisymmetricMesh`).
    pub fn for_mesh(bodies: Vec<MovingRigidBody>, ambient_fallback: ConsVar) -> Self {
        Self {
            bodies,
            nozzles: Vec::new(),
            ambient_fallback,
            policy: FreshCellPolicy::NormalInterpolated,
            wall_thermal: SolidWallThermal::MovingAdiabatic,
            n_markers: 128,
            axisymmetric: false,
            _mesh: PhantomData,
        }
    }

    /// Enable axisymmetric `(z, r)` mode:
    /// - excludes the `r < 0` symmetry-axis boundary ghost row (`j = 0, jr - 1`)
    ///   from solid-wall neighbor detection,
    /// - filters surface markers to the physical half-plane `r >= 0` with
    ///   revolved surface area `2π r ds`, and
    /// - tracks the radial-momentum hoop-pressure volumetric source
    ///   `∫_fluid (p / r) dV` in [`IbmBudget::hoop_source`] so all four
    ///   conserved quantities close to machine precision.
    pub fn with_axisymmetric(mut self, axisymmetric: bool) -> Self {
        self.axisymmetric = axisymmetric;
        self
    }

    /// Attach one or more moving nozzles to the rigid bodies.
    pub fn with_nozzles(mut self, nozzles: Vec<MovingNozzle>) -> Self {
        self.nozzles = nozzles;
        self
    }

    /// Select the fresh-cell / covered-cell treatment policy.
    pub fn with_fresh_cell_policy(mut self, policy: FreshCellPolicy) -> Self {
        self.policy = policy;
        self
    }

    /// Override the immersed-wall thermal boundary condition (defaults to
    /// [`SolidWallThermal::MovingAdiabatic`]).
    pub fn with_wall_thermal(mut self, wall_thermal: SolidWallThermal) -> Self {
        self.wall_thermal = wall_thermal;
        self
    }

    /// Override the number of analytic surface markers per body.
    pub fn with_markers(mut self, n_markers: usize) -> Self {
        self.n_markers = n_markers;
        self
    }
}

impl<M: StructuredMesh + 'static> Plugin for MovingBodyIbmPlugin<M> {
    fn build(&self, app: &mut App) {
        let amb = self.ambient_fallback;
        let stagnant = ConsVar::new(amb.rho, 0.0, 0.0, 0.0, amb.rho_e - amb.kinetic_energy());

        register_field_data!(app, SolidMask::default());
        app.add_resource(IbmGhostCells::default());
        app.add_resource(IbmMarkers::default());
        app.add_resource(WallForce::default());
        app.add_resource(MarkerForce::default());
        app.add_resource(self.wall_thermal.clone());
        app.add_resource(MovingBodies(self.bodies.clone()));
        app.add_resource(MovingNozzles(self.nozzles.clone()));
        app.add_resource(MovingNozzleCells::default());
        app.add_resource(IbmBudget::default());
        app.add_resource(MovingMaskState {
            initialized: false,
            ambient_fallback: amb,
            stagnant_fallback: stagnant,
            policy: self.policy,
            wall_thermal: self.wall_thermal.clone(),
            gas: None,
            eos: None,
            transport: None,
            wall_temperatures: HashMap::new(),
            n_markers: self.n_markers,
            axisymmetric: self.axisymmetric,
            prev_solid: Vec::new(),
            step_covered: Vec::new(),
            step_fresh: Vec::new(),
        });

        app.add_setup_system(read_gas, ScheduleSetupSet::PostSetup);
        app.add_setup_system(mark_moving_bodies::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(init_moving_mask_system::<M>, AfterInitialState);
        app.add_setup_system(
            init_moving_ghosts_budget_system::<M>,
            AfterInitialState,
        );
        app.add_setup_system(refuse_unreachable_samples::<M>, AfterInitialState);
        app.add_setup_system(
            apply_moving_wall_ghosts_system::<M>,
            AfterInitialState,
        );
        app.add_setup_system(
            apply_moving_nozzles_and_halo_system::<M>,
            AfterInitialState,
        );
        app.add_setup_system(
            rebuild_moving_markers_system::<M>,
            AfterInitialState,
        );
        app.add_update_system(read_gas, MeshScheduleSet::Setup);
        app.add_update_system(advance_moving_bodies_setup::<M>, MeshScheduleSet::PreHalo);
        app.add_update_system(fill_seam_mask::<M>, MeshScheduleSet::PreHalo);
        // Once for the fresh-cell reconstruction, and again so that the mirror samples
        // the reconstructed cells of the neighbouring ranks.
        app.add_update_system(fill_seam_ghosts::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(reconstruct_fresh_cells_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(rebuild_moving_ghosts_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(refuse_unreachable_samples::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(fill_seam_ghosts::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(
            rebuild_moving_markers_system::<M>,
            MeshScheduleSet::PreFlux,
        );
        app.add_update_system(
            apply_moving_wall_ghosts_system::<M>,
            MeshScheduleSet::PreFlux,
        );
        app.add_update_system(
            apply_moving_nozzles_and_halo_system::<M>,
            MeshScheduleSet::PreFlux,
        );
        app.add_update_system(exchange_wall_temperature::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(
            apply_subcell_nozzle_flux_system::<M>,
            MeshScheduleSet::PostFlux,
        );
        app.add_update_system(
            accumulate_inviscid_budget_system::<M>,
            MeshScheduleSet::PostFlux,
        );
        app.add_update_system(read_viscous_inputs, MeshScheduleSet::PostFlux);
        app.add_update_system(
            accumulate_viscous_budget_system::<M>,
            MeshScheduleSet::PostFlux,
        );
        app.add_update_system(zero_moving_solid_rhs, MeshScheduleSet::PostFlux);
        app.add_update_system(fill_seam_ghosts_after_step::<M>, MeshScheduleSet::Output);
        app.add_update_system(moving_wall_force_system::<M>, MeshScheduleSet::Output);
        app.add_update_system(moving_budget_output_system::<M>, MeshScheduleSet::Output);
        app.add_update_system(moving_marker_force_system::<M>, MeshScheduleSet::Output);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "moving_body_ibm"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh", "riemann_flux", "time_integrator"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moving_nozzle::NozzleStateSpec;
    use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin, SupersonicOutflow};
    use field_efvm_solver::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    };
    use field_core::{FieldDefaultPlugins, UniformMeshConfig};

    #[test]
    fn rigid_pose_rotation_and_wall_velocity() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let pose = RigidPose {
            position: [1.0, 2.0, 0.0],
            velocity: [0.5, -0.25, 0.0],
            angle_z: std::f64::consts::FRAC_PI_2,
            omega: [0.0, 0.0, 2.0],
        };
        // Local (1, 0, 0) rotated +90 deg -> world (1, 3, 0).
        let w = pose.local_to_world([1.0, 0.0, 0.0]);
        assert!((w[0] - 1.0).abs() < 1e-12);
        assert!((w[1] - 3.0).abs() < 1e-12);
        // Round-trip back to local.
        let l = pose.world_to_local(w);
        assert!((l[0] - 1.0).abs() < 1e-12 && l[1].abs() < 1e-12);
        // Wall velocity at world (1, 3, 0): r = (0, 1, 0), omega x r = (-2, 0, 0).
        let vw = pose.wall_velocity(w);
        assert!((vw[0] - (-1.5)).abs() < 1e-12);
        assert!((vw[1] - (-0.25)).abs() < 1e-12);
    }

    #[test]
    fn rounded_box_sdf_and_markers() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let shape = RigidBodyShape::RoundedBox2D {
            half_extents: [0.5, 0.4],
            corner_radius: 0.1,
        };
        assert!((shape.signed_distance_local([0.0, 0.0, 0.0]) + 0.4).abs() < 1e-12);
        assert!(shape.signed_distance_local([0.0, -0.4, 0.0]).abs() < 1e-12);
        assert!((shape.signed_distance_local([0.6, 0.0, 0.0]) - 0.1).abs() < 1e-12);
        let n_bot = shape.normal_local([0.0, -0.4, 0.0]);
        assert!(n_bot[0].abs() < 1e-6 && (n_bot[1] + 1.0).abs() < 1e-6);

        let markers = shape.generate_local_markers(128, 0.2, 0.0, 1);
        let area_sum: f64 = markers.iter().map(|m| m.2).sum();
        let exact_perim = 4.0 * 0.4 + 4.0 * 0.3 + 2.0 * std::f64::consts::PI * 0.1;
        assert!((area_sum - exact_perim * 0.2).abs() < 1e-10);
    }

    #[test]
    fn moving_body_with_nozzle_closes_discrete_budget_to_machine_precision() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let p_amb = 101_325.0;
        let t_amb = 300.0;
        let rho_amb = p_amb / (gas.r_gas * t_amb);
        let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

        let body = MovingRigidBody::new(
            0,
            RigidBodyShape::RoundedBox2D {
                half_extents: [0.20, 0.15],
                corner_radius: 0.04,
            },
            PrescribedMotion::ConstantVelocity {
                x0: [0.5, 0.65, 0.05],
                velocity: [0.0, -150.0, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            },
        );
        let noz = MovingNozzle::new(
            0,
            [0.0, -0.15, 0.0],
            [0.0, -1.0, 0.0],
            0.08,
            NozzleStateSpec::TotalConditions {
                p0: 300_000.0,
                t0: 800.0,
                mach_exit: 1.5,
            },
        );

        let cfg = UniformMeshConfig {
            nx: 24,
            ny: 24,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 0.1],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with(field_core::BoundarySide::XLo, SupersonicOutflow)
            .with(field_core::BoundarySide::XHi, SupersonicOutflow)
            .with(field_core::BoundarySide::YLo, SlipWall)
            .with(field_core::BoundarySide::YHi, SupersonicOutflow)
            .with(field_core::BoundarySide::ZLo, SlipWall)
            .with(field_core::BoundarySide::ZHi, SlipWall);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(CfdStatePlugin::new(move |_| amb))
            .add_plugins(IdealGasPlugin)
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.35,
                viscous: false,
                fixed_dt: None,
            }))
            .add_plugins(
                MovingBodyIbmPlugin::new(vec![body], amb)
                    .with_nozzles(vec![noz])
                    .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated),
            );
        app.prepare();

        // Run 120 full RK3 steps (360 substages) so the body crosses multiple cell rows while firing.
        for _ in 0..(120 * 3) {
            app.run();
        }

        let budget = app.get_resource_ref::<IbmBudget>().unwrap();
        let err = budget.closure_error();
        let scale_m = budget.initial_fluid.rho.abs().max(1.0);
        let scale_e = budget.initial_fluid.rho_e.abs().max(1.0);
        assert!(
            err.rho.abs() / scale_m < 1e-12,
            "mass closure error too large: {:.3e} (scale {:.3e})",
            err.rho,
            scale_m
        );
        assert!(
            err.rho_u.abs() / (scale_m * 300.0) < 1e-12,
            "x-mom closure error too large: {:.3e}",
            err.rho_u
        );
        assert!(
            err.rho_v.abs() / (scale_m * 300.0) < 1e-12,
            "y-mom closure error too large: {:.3e}",
            err.rho_v
        );
        assert!(
            err.rho_e.abs() / scale_e < 1e-12,
            "energy closure error too large: {:.3e} (scale {:.3e})",
            err.rho_e,
            scale_e
        );
        // Nozzle must have injected real positive mass and downward momentum.
        assert!(budget.nozzle_flux.rho > 0.0, "nozzle injected zero mass");
        assert!(
            budget.nozzle_flux.rho_v < 0.0,
            "downward nozzle should inject negative y-momentum"
        );
        // Body must have crossed at least one cell boundary.
        assert!(
            budget.n_covered_total > 0 && budget.n_fresh_total > 0,
            "expected cell transitions, got cov={} fresh={}",
            budget.n_covered_total,
            budget.n_fresh_total
        );
    }

    #[test]
    fn axisymmetric_moving_body_and_nozzle_budget_closure() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_axisym::{
            AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh,
            AxisymmetricMeshPlugin, AxisymmetricSolverPlugin,
        };
        use field_core::{BoundarySide, CommPlugin, FieldRegistryPlugin, FvMesh};

        let gas = IdealGas::air();
        let p_amb = 1.0e5;
        let t_amb = 300.0;
        let rho_amb = p_amb / (gas.r_gas * t_amb);
        let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

        // Logical x = z (axial, 0..3), logical y = r (radial, 0..1.5), nz = 1.
        let cfg = UniformMeshConfig {
            nx: 60,
            ny: 30,
            nz: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [3.0, 1.5, 0.05],
            ng: 2,
            ..Default::default()
        };

        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::XLo, SlipWall) // ground wall at z = 0
            .with(BoundarySide::XHi, SupersonicOutflow)
            .with(BoundarySide::YLo, AxisSymmetry) // symmetry axis r = 0
            .with(BoundarySide::YHi, SupersonicOutflow)
            .with_axis(2, SlipWall);

        // Sphere of radius R = 0.35 centered on axis r = 0, descending in -z.
        let r_body = 0.35;
        let body = MovingRigidBody::new(
            0,
            RigidBodyShape::Cylinder2D { radius: r_body },
            PrescribedMotion::ConstantVelocity {
                x0: [1.6, 0.0, 0.0],
                velocity: [-80.0, 0.0, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            },
        );
        let noz = MovingNozzle::new(
            0,
            [-r_body, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            0.14,
            NozzleStateSpec::TotalConditions {
                p0: 5.0e5,
                t0: 1500.0,
                mach_exit: 1.5,
            },
        );

        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
            .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| amb))
            .add_plugins(IdealGasPlugin)
            .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(StructuredBoundaryPlugin::<AxisymmetricMesh>::new(bcs))
            .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(
                SolverConfig {
                    cfl: 0.35,
                    viscous: false,
                    fixed_dt: None,
                },
            ))
            .add_plugins(
                MovingBodyIbmPlugin::<AxisymmetricMesh>::for_mesh(vec![body], amb)
                    .with_axisymmetric(true)
                    .with_nozzles(vec![noz])
                    .with_fresh_cell_policy(FreshCellPolicy::ConservativeRedistribute)
                    .with_markers(256),
            );
        app.prepare();

        // Check revolved sphere surface area 4*pi*R^2 and non-negative r.
        {
            let markers = app.get_resource_ref::<IbmMarkers>().unwrap();
            assert!(!markers.markers.is_empty());
            let mut total_area = 0.0;
            for m in &markers.markers {
                assert!(m.position[1] >= 0.0, "axisym marker has r < 0: {:?}", m.position);
                total_area += m.area;
            }
            let exact_sphere_area = 4.0 * std::f64::consts::PI * r_body * r_body;
            let rel_err = (total_area - exact_sphere_area).abs() / exact_sphere_area;
            assert!(
                rel_err < 5e-3,
                "axisym revolved sphere area {total_area:.6} vs exact {exact_sphere_area:.6} (rel err {rel_err:.3e})"
            );
        }

        // Advance 80 RK3 steps (240 substages) so the body crosses multiple axial cells.
        for _ in 0..(80 * 3) {
            app.run();
        }

        let budget = app.get_resource_ref::<IbmBudget>().unwrap();
        let err = budget.closure_error();
        let scale_m = budget.initial_fluid.rho.abs().max(1.0);
        let scale_e = budget.initial_fluid.rho_e.abs().max(1.0);
        assert!(
            err.rho.abs() / scale_m < 1e-12,
            "axisym mass closure error too large: {:.3e} (scale {:.3e})",
            err.rho,
            scale_m
        );
        assert!(
            err.rho_u.abs() / (scale_m * 300.0) < 1e-12,
            "axisym z-mom closure error too large: {:.3e}",
            err.rho_u
        );
        assert!(
            err.rho_v.abs() / (scale_m * 300.0) < 1e-12,
            "axisym r-mom closure error (with hoop source) too large: {:.3e}",
            err.rho_v
        );
        assert!(
            err.rho_e.abs() / scale_e < 1e-12,
            "axisym energy closure error too large: {:.3e} (scale {:.3e})",
            err.rho_e,
            scale_e
        );
        assert!(budget.hoop_source.rho_v > 0.0, "expected positive hoop-pressure source");
        assert!(budget.nozzle_flux.rho > 0.0, "axisym nozzle injected zero mass");
        assert!(
            budget.nozzle_flux.rho_u < 0.0,
            "downward (-z) axisym nozzle should inject negative z-momentum"
        );
        assert!(
            budget.n_covered_total > 0 && budget.n_fresh_total > 0,
            "expected axisym cell transitions, got cov={} fresh={}",
            budget.n_covered_total,
            budget.n_fresh_total
        );

        // Positivity and zero swirl in all fluid cells.
        let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("SolidMask");
        let state = reg.expect::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) || mask.solid[c] {
                continue;
            }
            let u = state.u[c];
            let p = gas.pressure(&u);
            assert!(u.rho > 0.0 && p > 0.0 && p.is_finite(), "positivity violated at cell {c}");
            assert!(
                u.rho_w.abs() < 1e-12,
                "spurious swirl rho_w = {:.3e} at cell {c}",
                u.rho_w
            );
        }
    }

    #[test]
    fn moving_body_wall_thermal_field_and_radiative_eq() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let p0 = 1.0e5;
        let t0 = 600.0;
        let rho0 = p0 / (gas.r_gas * t0);
        let amb = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t0));

        let cfg = UniformMeshConfig {
            nx: 24,
            ny: 24,
            nz: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.2, 1.2, 0.05],
            ng: 2,
            ..Default::default()
        };
        let n_tot = (cfg.nx + 2 * cfg.ng) * (cfg.ny + 2 * cfg.ng) * (cfg.nz + 2 * cfg.ng);

        for thermal in [
            SolidWallThermal::uniform_field(n_tot, 400.0),
            SolidWallThermal::RadiativeEquilibrium {
                emissivity: 0.85,
                t_ambient: 300.0,
            },
        ] {
            let bcs = BoundaryRegistry::default()
                .with_axis(0, SupersonicOutflow)
                .with_axis(1, SupersonicOutflow)
                .with_axis(2, SlipWall);
            let body = MovingRigidBody::new(
                0,
                RigidBodyShape::Cylinder2D { radius: 0.2 },
                PrescribedMotion::ConstantVelocity {
                    x0: [0.6, 0.6, 0.0],
                    velocity: [10.0, 0.0, 0.0],
                    angle_z: 0.0,
                    omega_z: 0.0,
                },
            );
            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: cfg.clone() })
                .add_plugins(CfdStatePlugin::new(move |_| amb))
                .add_plugins(IdealGasPlugin)
                .add_plugins(FluxPlugin::<UniformMesh>::hllc())
                .add_plugins(IntegratorPlugin::rk3())
                .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
                .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                    cfl: 0.3,
                    viscous: false,
                    fixed_dt: None,
                }))
                .add_plugins(
                    MovingBodyIbmPlugin::new(vec![body], amb).with_wall_thermal(thermal),
                );
            app.add_resource(Viscosity::Constant(1.8e-5));
            app.prepare();
            for _ in 0..9 {
                app.run();
            }
            let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
            assert!(!ghosts.cells.is_empty());
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            for &(idx, _) in &ghosts.cells {
                let pr = gas.cons_to_prim(&state.u[idx]);
                assert!(pr.t > 0.0 && pr.t.is_finite() && pr.rho > 0.0 && pr.p > 0.0);
            }
        }
    }

    #[test]
    fn subcell_circular_nozzle_eliminates_coarse_18_24_30_staircasing_and_conserves_fluxes() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let p_amb = 5_000.0;
        let t_amb = 300.0;
        let rho_amb = p_amb / (gas.r_gas * t_amb);
        // Supersonic co-flowing ambient (v_amb = -600 m/s, a_amb ~ 347 m/s) so
        // Davis wave speed S_R = max(v_L + a_L, v_R + a_R) < 0 strictly on every
        // face, isolating exact analytical Euler flux conservation from ambient
        // start-up shock transients.
        let amb_supersonic = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, -600.0, 0.0, p_amb, t_amb));
        let amb_quiescent = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

        let r_noz = 0.09;
        let exact_area = std::f64::consts::PI * r_noz * r_noz;
        let spec = NozzleStateSpec::TotalConditions {
            p0: 500_000.0,
            t0: 1200.0,
            mach_exit: 2.0,
        };
        let mdot_exact = spec.analytic_mass_flow(&gas, exact_area);
        let thrust_exact = spec.analytic_gross_thrust(&gas, exact_area);
        let edot_exact = spec.analytic_energy_flux_rel(&gas, exact_area);

        let run_case =
            |n: usize, ox_frac: f64, oz_frac: f64, subcell: bool, amb: ConsVar| -> (f64, f64, f64, f64, f64) {
                let h = 1.0 / n as f64;
                let cfg = UniformMeshConfig {
                    nx: n,
                    ny: 12,
                    nz: n,
                    ng: 2,
                    bounds_lo: [0.0, 0.0, 0.0],
                    bounds_hi: [1.0, 0.8, 1.0],
                    x_edges: None,
                    y_edges: None,
                    z_edges: None,
                };
                let bcs = BoundaryRegistry::default()
                    .with_axis(0, SupersonicOutflow)
                    .with(field_core::BoundarySide::YLo, SupersonicOutflow)
                    .with(field_core::BoundarySide::YHi, SupersonicOutflow)
                    .with_axis(2, SupersonicOutflow);

                let body = MovingRigidBody::new(
                    0,
                    RigidBodyShape::RoundedBox2D {
                        half_extents: [0.35, 0.15],
                        corner_radius: 0.02,
                    },
                    PrescribedMotion::Stationary {
                        position: [0.5 + ox_frac * h, 0.60, 0.5 + oz_frac * h],
                        angle_z: 0.0,
                    },
                );
                let noz = MovingNozzle::new(0, [0.0, -0.15, 0.0], [0.0, -1.0, 0.0], r_noz, spec)
                    .into_3d()
                    .with_subcell_flux_weighting(subcell);

                let mut app = App::new();
                app.add_plugins(FieldDefaultPlugins { mesh: cfg })
                    .add_plugins(CfdStatePlugin::new(move |_| amb))
                    .add_plugins(IdealGasPlugin)
                    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
                    .add_plugins(IntegratorPlugin::rk3())
                    .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
                    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                        cfl: 0.30,
                        viscous: false,
                        fixed_dt: None,
                    }))
                    .add_plugins(
                        MovingBodyIbmPlugin::new(vec![body], amb)
                            .with_nozzles(vec![noz])
                            .with_markers(32),
                    );
                app.prepare();

                let eff_area = app.get_resource_ref::<MovingNozzleCells>().unwrap().effective_area;

                // Advance 5 full RK3 steps (15 substeps).
                for _ in 0..15 {
                    app.run();
                }

                let sim_time = app.get_resource_ref::<SolverState>().unwrap().time;
                let budget = *app.get_resource_ref::<IbmBudget>().unwrap();
                let err = budget.closure_error();
                let scale_m = budget.initial_fluid.rho.abs().max(1.0);
                let scale_p = scale_m * 300.0;
                let scale_e = budget.initial_fluid.rho_e.abs().max(1.0);
                let max_closure = (err.rho.abs() / scale_m)
                    .max(err.rho_u.abs() / scale_p)
                    .max(err.rho_v.abs() / scale_p)
                    .max(err.rho_w.abs() / scale_p)
                    .max(err.rho_e.abs() / scale_e);

                let mdot_meas = budget.nozzle_flux.rho / sim_time;
                let thrust_meas = -budget.nozzle_flux.rho_v / sim_time;
                let edot_meas = budget.nozzle_flux.rho_e / sim_time;

                (eff_area, mdot_meas, thrust_meas, edot_meas, max_closure)
            };

        let mut sub_thrust_min = f64::INFINITY;
        let mut sub_thrust_max = f64::NEG_INFINITY;
        let mut stair_thrust_min = f64::INFINITY;
        let mut stair_thrust_max = f64::NEG_INFINITY;

        for &n in &[18usize, 24, 30] {
            for &(ox, oz) in &[(0.0, 0.0), (0.37, 0.29), (0.5, 0.5)] {
                let (eff_area, mdot, thrust, edot, closure) =
                    run_case(n, ox, oz, true, amb_supersonic);
                let area_rel = (eff_area - exact_area).abs() / exact_area;
                let mdot_rel = (mdot - mdot_exact).abs() / mdot_exact;
                let thrust_rel = (thrust - thrust_exact).abs() / thrust_exact;
                let edot_rel = (edot - edot_exact).abs() / edot_exact;

                assert!(
                    area_rel < 1e-12,
                    "sub-cell area error {area_rel:.3e} at n={n} off=({ox},{oz})"
                );
                assert!(
                    mdot_rel < 1e-12,
                    "sub-cell mdot error {mdot_rel:.3e} at n={n} off=({ox},{oz})"
                );
                assert!(
                    thrust_rel < 1e-12,
                    "sub-cell momentum-flux (thrust) error {thrust_rel:.3e} at n={n} off=({ox},{oz})"
                );
                assert!(
                    edot_rel < 1e-12,
                    "sub-cell energy-flux error {edot_rel:.3e} at n={n} off=({ox},{oz})"
                );
                assert!(
                    closure < 1e-12,
                    "discrete IbmBudget closure error {closure:.3e} at n={n} off=({ox},{oz})"
                );

                sub_thrust_min = sub_thrust_min.min(thrust);
                sub_thrust_max = sub_thrust_max.max(thrust);
            }

            // Quiescent-ambient plume check: sub-cell weighting holds <0.5% accuracy
            // and <1e-12 budget closure even with a quiescent start-up shock.
            let (q_area, q_mdot, q_thrust, _, q_closure) =
                run_case(n, 0.37, 0.29, true, amb_quiescent);
            assert!((q_area - exact_area).abs() / exact_area < 1e-12);
            assert!((q_mdot - mdot_exact).abs() / mdot_exact < 5e-3);
            assert!((q_thrust - thrust_exact).abs() / thrust_exact < 5e-3);
            assert!(q_closure < 1e-12);

            // Compare against binary staircased baseline on the same 18/24/30 grids.
            let (_, _, thrust_stair_0, _, _) = run_case(n, 0.0, 0.0, false, amb_supersonic);
            let (_, _, thrust_stair_h, _, _) = run_case(n, 0.5, 0.5, false, amb_supersonic);
            stair_thrust_min = stair_thrust_min.min(thrust_stair_0).min(thrust_stair_h);
            stair_thrust_max = stair_thrust_max.max(thrust_stair_0).max(thrust_stair_h);
        }

        let sub_spread = (sub_thrust_max - sub_thrust_min) / thrust_exact;
        let stair_spread = (stair_thrust_max - stair_thrust_min) / thrust_exact;
        assert!(
            sub_spread < 1e-11,
            "sub-cell weighted thrust spread across 18/24/30 grids & offsets too large: {sub_spread:.3e}"
        );
        assert!(
            stair_spread > 0.25,
            "expected >25% staircased thrust sensitivity across 18/24/30 grids, got {:.1}%",
            100.0 * stair_spread
        );
    }
}
