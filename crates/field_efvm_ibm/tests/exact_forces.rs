//! `WallForce`, `MarkerForce` and the wall heat flux equal values known from geometry
//! alone, wherever the body lies in the domain and whichever way a periodic boundary wraps.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use std::ops::Range;

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use field_efvm_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_ibm::field_geom::{box_mesh, cylinder_mesh};
use field_efvm_ibm::{
    collect_cylinder_staircase_faces, compute_wall_heat_flux, compute_wall_heat_flux_per_cell,
    markers_sampled_by_rank, wrapped_axes, AxisBox, BoxIbmPlugin, Cylinder, CylinderIbmPlugin,
    GhostCellIbmPluginFor, IbmMarkers, MarkerError, MarkerForce, MeshBody, MeshIbmPlugin,
    MovingBodyIbmPlugin, MovingRigidBody, Plane, PlaneIbmPlugin, PrescribedMotion,
    RigidBodyShape, SolidWallThermal, SphereBody, SphereIbmPlugin, TractionSample, WallForce,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::{CommBackend, CommResource, SingleProcessComm};

/// Cells along x and y on the unit square, for cubes.
const N: usize = 16;
const DX: f64 = 1.0 / N as f64;
/// Half width of a box and radius of a round body: three cells.
const HALF: f64 = 3.0 * DX;
/// Corner radius of a moving box.
const ROUNDING: f64 = DX;
const P0: f64 = 1.0e5;
const GRADIENT: f64 = 2.0e4;
const SHEAR_RATE: f64 = 10.0;
const MU: f64 = 0.05;
/// Temperature of an isothermal wall.
const T_WALL: f64 = 300.0;
const T_FLUID: f64 = 400.0;
const T_GRADIENT: Vec3 = [60.0, 90.0, 120.0];
/// Largest error, as a fraction of the natural force on one body face.
const BAND: f64 = 1.0e-9;
/// The same for a sum over markers against the integral over the true surface. The
/// largest error is that of the 2000 markers of a sphere cut into a thin slice.
const QUADRATURE: f64 = 0.015;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    Box,
    MeshBox,
    /// Solid below the centre's y.
    Plane,
    Sphere,
    Cylinder,
    MeshCylinder,
    MovingCylinder,
    MovingSphere,
    /// Square, with rounded corners.
    MovingBox,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Flow {
    Uniform,
    /// Pressure rises along x and y: buoyancy.
    Linear,
    /// Pressure rises along y.
    Hydrostatic,
    Shear,
    /// Uniform temperature above that of the wall.
    Warm,
    /// Temperature rises along each axis.
    WarmLinear,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Grid {
    Cubes,
    /// Cells three times longer along x than along y and z.
    Flat,
    /// Cells up to twice as wide in the middle of x and y as at the ends.
    Graded,
}

/// A thermal wall condition whose heat flux follows from the fluid temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wall {
    Isothermal,
    /// Prescribed cell by cell.
    Field,
    /// Read from the solid cells, which are set to [`T_WALL`].
    Radiative,
    Adiabatic,
}

/// Who wraps the periodic axes.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wrap {
    Halo,
    Plugin,
}

#[derive(Clone, Copy, Debug)]
struct Case {
    place: &'static str,
    shape: Shape,
    flow: Flow,
    centre: Vec3,
    grid: Grid,
    /// Thickness along z in units of [`DX`]; one means a single cell.
    layers: usize,
    periodic: [bool; 3],
    wrap: Wrap,
    /// Whether a body that crosses a periodic boundary has its images.
    images: bool,
}

impl Shape {
    fn moves(self) -> bool {
        matches!(self, Self::MovingCylinder | Self::MovingSphere | Self::MovingBox)
    }

    /// Whether the plugin puts markers on the surface.
    fn has_markers(self) -> bool {
        self.moves() || matches!(self, Self::Cylinder | Self::Sphere)
    }
}

impl Case {
    fn cells(&self) -> [usize; 3] {
        match self.grid {
            Grid::Flat => [N, 3 * N, if self.layers == 1 { 1 } else { 3 * self.layers }],
            _ => [N, N, self.layers],
        }
    }

    fn extent(&self) -> Vec3 {
        [1.0, 1.0, self.layers as f64 * DX]
    }

    /// The cell faces along `axis`.
    fn edges(&self, axis: usize) -> Vec<f64> {
        let n = self.cells()[axis];
        let middle = |i: usize| (std::f64::consts::PI * (i as f64 + 0.5) / n as f64).sin();
        let mut edges = vec![0.0];
        for i in 0..n {
            let graded = self.grid == Grid::Graded && axis < 2;
            edges.push(edges[i] + if graded { 1.0 + middle(i) } else { 1.0 });
        }
        edges.iter().map(|e| e * self.extent()[axis] / edges[n]).collect()
    }

    /// The body centres: the body, then its images one period up each periodic axis.
    fn centres(&self) -> Vec<Vec3> {
        let mut centres = vec![self.centre];
        for a in 0..2 {
            if self.images && self.periodic[a] {
                for mut image in centres.clone() {
                    image[a] += 1.0;
                    centres.push(image);
                }
            }
        }
        centres
    }

    /// Half the length of a box along z; a thin mesh cuts through every body.
    fn half_z(&self) -> f64 {
        if self.layers == 1 || self.shape == Shape::MovingBox { 2.0 } else { HALF }
    }

    fn solid(&self, x: Vec3) -> bool {
        self.centres().iter().any(|c| {
            let d = [0, 1, 2].map(|a| x[a] - c[a]);
            match self.shape {
                Shape::Plane => d[1] < 0.0,
                Shape::Box | Shape::MeshBox => {
                    d[0].abs() < HALF && d[1].abs() < HALF && d[2].abs() < self.half_z()
                }
                Shape::MovingBox => {
                    let past = [0, 1].map(|a| (d[a].abs() - (HALF - ROUNDING)).max(0.0));
                    past[0].hypot(past[1]) < ROUNDING
                }
                Shape::Sphere | Shape::MovingSphere => {
                    d.iter().map(|v| v * v).sum::<f64>() < HALF * HALF
                }
                _ => d[0] * d[0] + d[1] * d[1] < HALF * HALF,
            }
        })
    }

    /// The fluid's temperature, for a flow that sets it.
    fn temperature(&self, x: Vec3) -> Option<f64> {
        match self.flow {
            Flow::Warm => Some(T_FLUID),
            Flow::WarmLinear => Some(T_FLUID + (0..3).map(|a| T_GRADIENT[a] * x[a]).sum::<f64>()),
            _ => None,
        }
    }

    fn state(&self, x: Vec3) -> ConsVar {
        let [p, u] = self.fluid(x);
        let gas = IdealGas::air();
        let rho = self.temperature(x).map_or(1.2, |t| p / (gas.r_gas * t));
        gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, 0.0))
    }

    /// Pressure and x-velocity.
    fn fluid(&self, x: Vec3) -> [f64; 2] {
        match self.flow {
            Flow::Uniform | Flow::Warm | Flow::WarmLinear => [P0, 0.0],
            Flow::Linear => [P0 + GRADIENT * (0.5 * x[0] + x[1]), 0.0],
            Flow::Hydrostatic => [P0 + GRADIENT * x[1], 0.0],
            Flow::Shear => [P0, SHEAR_RATE * x[1]],
        }
    }

    /// Every face between a solid cell and a fluid cell inside the domain.
    fn faces(&self) -> Vec<Face> {
        let cells = self.cells();
        let edges = [0, 1, 2].map(|a| self.edges(a));
        let centre = |i: [usize; 3]| [0, 1, 2].map(|a| 0.5 * (edges[a][i[a]] + edges[a][i[a] + 1]));
        let width = |a: usize, i: [usize; 3]| edges[a][i[a] + 1] - edges[a][i[a]];
        let mut faces = Vec::new();
        for n in 0..cells.iter().product::<usize>() {
            let i = [n % cells[0], n / cells[0] % cells[1], n / (cells[0] * cells[1])];
            if !self.solid(centre(i)) {
                continue;
            }
            for axis in 0..3 {
                for up in [false, true] {
                    let edge = i[axis] == if up { cells[axis] - 1 } else { 0 };
                    if edge && !self.periodic[axis] {
                        continue;
                    }
                    let mut j = i;
                    j[axis] = (i[axis] + if up { 1 } else { cells[axis] - 1 }) % cells[axis];
                    if self.solid(centre(j)) {
                        continue;
                    }
                    faces.push(Face {
                        cell: n,
                        axis,
                        up,
                        area: width((axis + 1) % 3, i) * width((axis + 2) % 3, i),
                        solid: centre(i),
                        fluid: centre(j),
                        solid_width: width(axis, i),
                        fluid_width: width(axis, j),
                    });
                }
            }
        }
        faces
    }

    /// The pressure and viscous force on every face between a solid cell and a fluid
    /// cell, with the fluid at its cell's centre.
    fn exact(&self) -> [Vec3; 2] {
        let mut force = [[0.0; 3]; 2];
        for f in self.faces() {
            let [p, u] = self.fluid(f.fluid);
            force[0][f.axis] -= if f.up { p } else { -p } * f.area;
            if f.axis != 0 {
                force[1][0] += MU * u / (0.5 * f.fluid_width) * f.area;
            }
        }
        force
    }

    /// The heat into each solid cell that touches fluid and the area it crosses.
    fn exact_heat(&self, wall: Wall) -> Vec<[f64; 2]> {
        let gas = IdealGas::air();
        let conductivity = MU * gas.cp(T_WALL) / PR.0;
        let mut cells = std::collections::BTreeMap::new();
        for f in self.faces() {
            let t = self.temperature(f.fluid).expect("a flow with a temperature");
            let gradient = match wall {
                Wall::Isothermal => (t - T_WALL) / (0.5 * f.fluid_width),
                Wall::Field => (t - field_temperature(f.solid)) / (0.5 * f.fluid_width),
                Wall::Radiative => (t - T_WALL) / (0.5 * (f.solid_width + f.fluid_width)),
                Wall::Adiabatic => 0.0,
            };
            let cell = cells.entry(f.cell).or_insert([0.0; 2]);
            cell[0] += conductivity * gradient * f.area;
            cell[1] += f.area;
        }
        cells.into_values().collect()
    }

    /// Whether the body reaches past a periodic boundary with no image there.
    fn lacks_image(&self) -> bool {
        let round = matches!(self.shape, Shape::Sphere | Shape::MovingSphere);
        let size = self.extent();
        !self.images
            && (0..if round { 3 } else { 2 }).any(|a| {
                self.periodic[a] && self.centre[a].min(size[a] - self.centre[a]) < HALF
            })
    }

    /// The force of uniform pressure on the part of the true surface that no wall cuts
    /// off or covers.
    fn exact_on_surface(&self) -> Vec3 {
        let size = self.extent();
        let mut force = [0.0; 3];
        let mut add = |from_centre: Vec3, normal: Vec3, area: f64| {
            let x = [0, 1, 2].map(|a| from_centre[a] + self.centre[a]);
            let wet = (0..3).all(|a| {
                let (low, high) = (normal[a] < -0.999999, normal[a] > 0.999999);
                self.periodic[a]
                    || x[a] > if low { 1.0e-9 } else { -1.0e-9 }
                        && x[a] < size[a] + if high { -1.0e-9 } else { 1.0e-9 }
            });
            if wet {
                (0..3).for_each(|a| force[a] -= P0 * normal[a] * area);
            }
        };
        const M: usize = 1000;
        let tau = std::f64::consts::TAU;
        let depth = size[2];
        for m in 0..M {
            let (y, x) = (tau * (m as f64 + 0.5) / M as f64).sin_cos();
            match self.shape {
                Shape::Sphere | Shape::MovingSphere => {
                    for k in 0..M {
                        let z = 2.0 * (k as f64 + 0.5) / M as f64 - 1.0;
                        let r = (1.0 - z * z).sqrt();
                        let n = [r * x, r * y, z];
                        let area = 2.0 * tau * HALF * HALF / (M * M) as f64;
                        add(n.map(|v| v * HALF), n, area);
                    }
                }
                Shape::MovingBox => {
                    let flat = HALF - ROUNDING;
                    let (cx, cy) = (flat.copysign(x), flat.copysign(y));
                    let arc = tau * ROUNDING / M as f64 * depth;
                    add([cx + ROUNDING * x, cy + ROUNDING * y, 0.0], [x, y, 0.0], arc);
                    let along = flat * (2.0 * (m as f64 + 0.5) / M as f64 - 1.0);
                    let area = 2.0 * flat / M as f64 * depth;
                    for s in [-1.0, 1.0] {
                        add([along, s * HALF, 0.0], [0.0, s, 0.0], area);
                        add([s * HALF, along, 0.0], [s, 0.0, 0.0], area);
                    }
                }
                _ => {
                    let area = tau * HALF / M as f64 * depth;
                    add([HALF * x, HALF * y, 0.0], [x, y, 0.0], area);
                }
            }
        }
        force
    }

    /// The exact pressure force on a box, from its corners.
    fn box_pressure(&self) -> Vec3 {
        let size = self.extent();
        let half = [HALF, HALF, self.half_z()];
        let lo = [0, 1, 2].map(|a| (self.centre[a] - half[a]).max(0.0));
        let hi = [0, 1, 2].map(|a| (self.centre[a] + half[a]).min(size[a]));
        [0, 1, 2].map(|a| {
            let (b, c) = ((a + 1) % 3, (a + 2) % 3);
            let area = (hi[b] - lo[b]) * (hi[c] - lo[c]);
            let mean = |at: f64| {
                let mut x = [0, 1, 2].map(|d| 0.5 * (lo[d] + hi[d]));
                x[a] = at;
                self.fluid(x)[0]
            };
            let below = if lo[a] > 0.0 { mean(lo[a] - 0.5 * DX) } else { 0.0 };
            let above = if hi[a] < size[a] { mean(hi[a] + 0.5 * DX) } else { 0.0 };
            (below - above) * area
        })
    }
}

/// A face between a solid and a fluid cell, from geometry alone.
struct Face {
    /// Which solid cell.
    cell: usize,
    axis: usize,
    /// Whether the fluid is on the high side.
    up: bool,
    area: f64,
    /// The cell centres.
    solid: Vec3,
    fluid: Vec3,
    /// The cell widths across the face.
    solid_width: f64,
    fluid_width: f64,
}

const PR: Prandtl = Prandtl(0.72);

/// The temperature of a [`Wall::Field`] cell.
fn field_temperature(x: Vec3) -> f64 {
    T_WALL + 30.0 * x[0] - 20.0 * x[1]
}

struct Undecomposed;

impl Plugin for Undecomposed {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

fn conserved([p, u]: [f64; 2]) -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, 0.0, 0.0, p, 0.0))
}

fn add_body(app: &mut App, case: Case) {
    let still = conserved([P0, 0.0]);
    let centres = case.centres();
    let half = [HALF, HALF, case.half_z()];
    let corners = |c: &Vec3| ([0, 1, 2].map(|a| c[a] - half[a]), [0, 1, 2].map(|a| c[a] + half[a]));
    let mesh_bodies = |mesh: &dyn Fn(&Vec3) -> field_efvm_ibm::field_geom::TriangleMesh| {
        let bodies = centres.iter().map(|c| MeshBody::from_mesh(&mesh(c)).unwrap()).collect();
        MeshIbmPlugin::<UniformMesh>::with_bodies(bodies, still)
    };
    let moving = |shape| {
        let bodies = centres.iter().enumerate().map(|(id, &x0)| {
            let velocity = [0.0; 3];
            let motion =
                PrescribedMotion::ConstantVelocity { x0, velocity, angle_z: 0.0, omega_z: 0.0 };
            MovingRigidBody::new(id as u32, shape, motion)
        });
        MovingBodyIbmPlugin::new(bodies.collect(), still).with_markers(2000)
    };
    match case.shape {
        Shape::Box => {
            let boxes = centres.iter().map(|c| AxisBox::new(corners(c).0, corners(c).1)).collect();
            app.add_plugins(BoxIbmPlugin::<UniformMesh>::with_boxes(boxes, still))
        }
        Shape::MeshBox => {
            app.add_plugins(mesh_bodies(&|c| box_mesh(corners(c).0, corners(c).1)))
        }
        Shape::Plane => {
            let plane = Plane::new(case.centre, [0.0, 1.0, 0.0]);
            app.add_plugins(PlaneIbmPlugin::<UniformMesh>::new(plane, still))
        }
        Shape::Sphere => {
            let spheres = centres.iter().map(|&c| SphereBody::fixed(c, HALF)).collect();
            app.add_plugins(SphereIbmPlugin::new(spheres, still))
        }
        Shape::Cylinder => {
            let cylinder = |c: &Vec3| Cylinder { center_xy: [c[0], c[1]], radius: HALF };
            let cylinders = centres.iter().map(cylinder).collect();
            app.add_plugins(CylinderIbmPlugin::with_cylinders(cylinders, still))
        }
        Shape::MeshCylinder => app
            .add_plugins(mesh_bodies(&|c| cylinder_mesh([c[0], c[1], 0.0], HALF, 4.0, 128))),
        Shape::MovingCylinder => {
            app.add_plugins(moving(RigidBodyShape::Cylinder2D { radius: HALF }))
        }
        Shape::MovingSphere => app.add_plugins(moving(RigidBodyShape::Sphere { radius: HALF })),
        Shape::MovingBox => app.add_plugins(moving(RigidBodyShape::RoundedBox2D {
            half_extents: [HALF; 2],
            corner_radius: ROUNDING,
        })),
    };
}

/// Two steps, too short for the fluid to change.
fn run(case: Case) -> App {
    let mut app = build(case, move |x| case.state(x), 1.0e-15, true);
    app.run();
    app.run();
    app
}

/// 20 steps of a flow that varies along x, with the body and the fluid moved by `shift`.
/// Inviscid: next to a boundary the plugin wraps, the viscous flux is not that inside.
fn run_flow(mut case: Case, shift: f64) -> App {
    case.centre[0] += shift;
    let tau = std::f64::consts::TAU;
    let fluid = move |x: Vec3| {
        let (wave, across) = ((tau * (x[0] - shift)).sin(), (tau * x[1]).cos());
        [P0 * (1.0 + 0.2 * wave * across), 60.0 + 30.0 * across]
    };
    let mut app = build(case, move |x| conserved(fluid(x)), 2.0e-5, false);
    for _ in 0..20 {
        app.run();
    }
    app
}

fn build(
    case: Case,
    fluid: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static,
    dt: f64,
    viscous: bool,
) -> App {
    let mut app = App::new();
    // On several ranks only the halo can wrap, so `Wrap::Plugin` runs on each alone.
    if case.wrap == Wrap::Plugin {
        app.add_plugins(Undecomposed);
    } else {
        app.add_plugins(CommPlugin);
    }
    let [nx, ny, nz] = case.cells();
    let mesh = UniformMeshPlugin::new(UniformMeshConfig {
        nx,
        ny,
        nz,
        // Flat cells mirror up to three rows away, which a rank seam must hold.
        ng: if case.grid == Grid::Flat { 3 } else { 2 },
        bounds_lo: [0.0; 3],
        bounds_hi: case.extent(),
        x_edges: (case.grid == Grid::Graded).then(|| case.edges(0)),
        y_edges: (case.grid == Grid::Graded).then(|| case.edges(1)),
        z_edges: None,
    });
    let in_halo = case.periodic.map(|p| p && case.wrap == Wrap::Halo);
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(mesh.with_halo_periodicity(HaloPeriodicity::on(in_halo)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(fluid));
    app.add_resource(Viscosity::Constant(MU));
    if !case.shape.moves() {
        app.add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new());
    }
    add_body(&mut app, case);
    let sides = (0..3).fold(BoundaryRegistry::default(), |sides, a| {
        if case.periodic[a] { sides.with_axis(a, Periodic) } else { sides.with_axis(a, SlipWall) }
    });
    app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: Some(dt),
            viscous,
        }));
    app.prepare();
    app
}

/// Each place a body can take: its name, centre and periodic axes.
fn places(layers: Range<usize>) -> Vec<(&'static str, Vec3, [bool; 3], bool)> {
    let z = 0.5 * layers.len() as f64 * DX;
    let (walls, x) = ([false; 3], [true, false, false]);
    let mut places = vec![
        ("free", [0.5, 0.5, z], walls, false),
        ("on the floor", [0.5, HALF, z], walls, false),
        ("half below the floor", [0.5, 0.0, z], walls, false),
        ("under the ceiling", [0.5, 1.0 - HALF, z], walls, false),
        ("in an edge", [HALF, HALF, z], walls, false),
        ("cut by an edge", [1.0, 0.0, z], walls, false),
        ("free, periodic", [0.5, 0.5, z], x, false),
        ("flush with a periodic boundary", [HALF, 0.5, z], x, false),
        ("flush, on the floor", [1.0 - HALF, HALF, z], x, false),
        ("across a periodic boundary", [2.0 * DX, 0.5, z], x, true),
        ("across, half below the floor", [0.0, 0.0, z], x, true),
        ("across, without its image", [2.0 * DX, 0.5, z], x, false),
        ("across a periodic edge", [0.0, 2.0 * DX, z], [true, true, false], true),
        ("free, periodic in z", [0.5, 0.5, z], [false, false, true], false),
    ];
    if layers.len() > 1 {
        places.extend([
            ("in a corner", [HALF; 3], walls, false),
            ("cut by a corner", [0.0, 1.0, 0.0], walls, false),
        ]);
    }
    places
}

fn cases() -> Vec<Case> {
    let shapes = [
        Shape::Box,
        Shape::MeshBox,
        Shape::Plane,
        Shape::Sphere,
        Shape::Cylinder,
        Shape::MeshCylinder,
        Shape::MovingCylinder,
        Shape::MovingSphere,
        Shape::MovingBox,
    ];
    let on_flat_cells_in_3d =
        [Shape::Box, Shape::Plane, Shape::Sphere, Shape::Cylinder, Shape::MovingBox];
    let flows = [
        Flow::Uniform,
        Flow::Linear,
        Flow::Hydrostatic,
        Flow::Shear,
        Flow::Warm,
        Flow::WarmLinear,
    ];
    let mut cases = Vec::new();
    for layers in [1, 8] {
        for (place, centre, periodic, images) in places(0..layers) {
            for shape in shapes {
                // A plane has no image: it already spans the domain.
                if shape == Shape::Plane && periodic[1] {
                    continue;
                }
                let images = images && shape != Shape::Plane;
                for flow in flows {
                    for wrap in [Wrap::Halo, Wrap::Plugin] {
                        // The halo wraps no axis with fewer cells than ghost layers.
                        let possible = match wrap {
                            Wrap::Halo => !periodic[2] || layers > 1,
                            Wrap::Plugin => periodic.contains(&true),
                        };
                        if !possible {
                            continue;
                        }
                        let cubes = Case {
                            place,
                            shape,
                            flow,
                            centre,
                            grid: Grid::Cubes,
                            layers,
                            periodic,
                            wrap,
                            images,
                        };
                        cases.push(cubes);
                        // One flow gives both the pressure force and the heat.
                        if flow == Flow::WarmLinear || flow == Flow::Shear && layers == 1 {
                            if layers == 1 || on_flat_cells_in_3d.contains(&shape) {
                                cases.push(Case { grid: Grid::Flat, ..cubes });
                            }
                            cases.push(Case { grid: Grid::Graded, ..cubes });
                        }
                    }
                }
            }
        }
    }
    cases
}

/// The largest difference between two forces, over `scale`; infinite if one is not a number.
fn error(force: Vec3, exact: Vec3, scale: f64) -> f64 {
    force.iter().zip(exact).fold(0.0, |worst: f64, (f, e)| {
        let d = (f - e).abs() / scale;
        if d.is_nan() { f64::INFINITY } else { worst.max(d) }
    })
}

/// The force on one face of a box for each of pressure and shear.
fn scales(case: Case) -> [f64; 2] {
    let area = 2.0 * HALF * case.extent()[2].min(2.0 * HALF);
    [P0 * area, MU * SHEAR_RATE * area]
}

#[test]
fn the_exact_force_on_a_box_is_the_one_from_its_corners() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for case in cases() {
        let boxed = case.shape == Shape::Box && case.grid == Grid::Cubes;
        if boxed && case.periodic == [false; 3] {
            let worst = error(case.exact()[0], case.box_pressure(), scales(case)[0]);
            assert!(worst < 1.0e-12, "{case:?}: {:?} {:?}", case.exact()[0], case.box_pressure());
        }
    }
}

/// Collects the failed checks and prints every one on rank 0.
struct Verdicts<'a> {
    comm: &'a dyn CommBackend,
    failed: Vec<String>,
}

impl Verdicts<'_> {
    /// Checks that `worst` is within `band` on every rank.
    fn check(&mut self, worst: f64, band: f64, what: impl std::fmt::Display) {
        let worst = -self.comm.all_reduce_min_f64(-worst);
        let verdict = if worst <= band { "PASS" } else { "FAIL" };
        let line = format!("{verdict} error {worst:.1e}, {what}");
        if self.comm.rank() == 0 {
            println!("{line}");
        }
        if verdict == "FAIL" {
            self.failed.push(line);
        }
    }
}

fn name(case: Case) -> String {
    let Case { place, layers, grid, shape, flow, wrap, .. } = case;
    format!("{place}, {layers} layers, {grid:?}, {shape:?}, {flow:?}, {wrap:?}")
}

fn check_wall_force(case: Case, app: &App, verdicts: &mut Verdicts) {
    let force = app.get_resource_ref::<WallForce>().unwrap();
    let (exact, [pressure, shear]) = (case.exact(), scales(case));
    let worst =
        error(force.pressure, exact[0], pressure).max(error(force.viscous, exact[1], shear));
    let what = format!(
        "WallForce, {}: pressure {:.3?} exact {:.3?}, viscous x {:.5} exact {:.5}",
        name(case), force.pressure, exact[0], force.viscous[0], exact[1][0],
    );
    verdicts.check(worst, BAND, what);
}

/// The total heat and area on every rank, and the largest heat flux into one cell.
fn check_wall_heat(case: Case, app: &App, verdicts: &mut Verdicts) {
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(MU);
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let sides = app.get_resource_ref::<BoundaryRegistry>();
    let wraps = wrapped_axes(&*mesh, sides.as_deref());
    let mask = reg.expect::<SolidMask>("SolidMask");
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let at_wall = gas.prim_to_cons(&PrimVar::new(P0 / (gas.r_gas * T_WALL), 0.0, 0.0, 0.0, P0, 0.0));
    for (u, _) in state.u.iter_mut().zip(&mask.solid).filter(|(_, solid)| **solid) {
        *u = at_wall;
    }
    let field = (0..mesh.n_cells_total()).map(|c| field_temperature(mesh.cell_centroid(c)));
    let field = SolidWallThermal::Field(field.collect());

    for wall in [Wall::Isothermal, Wall::Field, Wall::Radiative, Wall::Adiabatic] {
        let thermal = match wall {
            Wall::Isothermal => &SolidWallThermal::Isothermal(T_WALL),
            Wall::Field => &field,
            Wall::Radiative => {
                &SolidWallThermal::RadiativeEquilibrium { emissivity: 0.8, t_ambient: 0.0 }
            }
            Wall::Adiabatic => &SolidWallThermal::Adiabatic,
        };
        let exact = case.exact_heat(wall);
        let sum = |n: usize| exact.iter().map(|cell| cell[n]).sum::<f64>();
        let (heat, area) = compute_wall_heat_flux(
            &*mesh, &state, &mask, &gas, visc, PR, thermal, wraps, &*comm.0,
        );
        let per_cell =
            compute_wall_heat_flux_per_cell(&*mesh, &state, &mask, &gas, visc, PR, thermal, wraps);
        let all = |v: f64| comm.0.all_reduce_sum_f64(v);
        let summed = all(per_cell.iter().map(|c| c.1).sum());
        let largest = -comm.0.all_reduce_min_f64(
            per_cell.iter().map(|c| -c.1 / c.2).fold(f64::INFINITY, f64::min),
        );
        let exact_largest = exact.iter().map(|c| c[0] / c[1]).fold(f64::NEG_INFINITY, f64::max);
        let touches_fluid = !exact.is_empty();
        let relative = |v: f64, exact: f64| match (v - exact).abs() {
            d if d.is_nan() => f64::INFINITY,
            d => if exact == 0.0 { d } else { d / exact },
        };
        let worst = relative(heat, sum(0))
            .max(relative(area, sum(1)))
            .max(relative(summed, sum(0)))
            .max(if touches_fluid { relative(largest, exact_largest) } else { 0.0 })
            .max((all(per_cell.len() as f64) - exact.len() as f64).abs());
        let what = format!(
            "wall heat, {wall:?}, {}: {heat:.5} W exact {:.5}, {area:.6} m2 exact {:.6}, \
             largest {largest:.3} exact {exact_largest:.3}",
            name(case), sum(0), sum(1),
        );
        verdicts.check(worst, BAND, what);
        if case.shape == Shape::Cylinder && !case.images {
            let centre = [case.centre[0], case.centre[1]];
            let faces = collect_cylinder_staircase_faces(
                &*mesh, &state, &mask, &gas, visc, PR, thermal, centre, 180.0, wraps,
            );
            let heat = all(faces.iter().map(|f| f.q_face_wm2 * f.area_m2).sum());
            let area = all(faces.iter().map(|f| f.area_m2).sum());
            let worst = relative(heat, sum(0)).max(relative(area, sum(1)));
            let what = format!(
                "staircase faces, {wall:?}, {}: {heat:.5} W exact {:.5}, {area:.6} m2 exact {:.6}",
                name(case), sum(0), sum(1),
            );
            verdicts.check(worst, BAND, what);
        }
    }
}

fn check_marker_force(case: Case, app: &App, verdicts: &mut Verdicts) {
    let force = *app.get_resource_ref::<MarkerForce>().unwrap();
    let [pressure, shear] = scales(case);
    if case.lacks_image() {
        let refused = force.total().iter().all(|f| f.is_nan());
        let what = format!("MarkerForce, {}: not defined, {:.3?}", name(case), force.pressure);
        verdicts.check(if refused { 0.0 } else { 1.0 }, 0.0, what);
        return;
    }
    if case.flow == Flow::Uniform || case.grid != Grid::Cubes && case.flow == Flow::WarmLinear {
        let exact = case.exact_on_surface();
        let what =
            format!("MarkerForce, {}: {:.3?} surface {exact:.3?}", name(case), force.pressure);
        verdicts.check(error(force.pressure, exact, pressure), QUADRATURE, what);
    }
    // The boundary plugin does not set the ghosts where a periodic side meets a wall, and
    // the mirror in the box's lower edge reads them.
    let unset_ghosts = case.wrap == Wrap::Plugin
        && case.shape == Shape::MovingBox
        && case.centre[1] == HALF;
    if case.grid == Grid::Flat && case.place == "under the ceiling" {
        check_refused_offset(case, app, verdicts);
    }
    // Only an even grid looks the same from both places.
    let same_grid = case.grid != Grid::Graded;
    let moved = matches!(case.flow, Flow::Uniform | Flow::Hydrostatic | Flow::Shear);
    if case.periodic == [true, false, false] && moved && same_grid && !unset_ghosts {
        let mut inside = case;
        inside.centre[0] = 0.5;
        inside.images = false;
        let same = *run(inside).get_resource_ref::<MarkerForce>().unwrap();
        let worst = error(force.pressure, same.pressure, pressure)
            .max(error(force.viscous, same.viscous, shear));
        let what = format!(
            "MarkerForce, {}: {:.3?} inside {:.3?}, viscous x {:.5} inside {:.5}",
            name(case), force.pressure, same.pressure, force.viscous[0], same.viscous[0],
        );
        verdicts.check(worst, BAND, what);
    }
}

/// A sample offset that reaches past the ghost cells is an error, not a lost marker.
fn check_refused_offset(case: Case, app: &App, verdicts: &mut Verdicts) {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let sample = TractionSample {
        mesh: &*app.get_resource_ref::<UniformMesh>().unwrap(),
        state: &reg.expect::<CfdState>("CfdState"),
        mask: &reg.expect::<SolidMask>("SolidMask"),
        eos: &IdealGas::air(),
        sample_offset: DX,
        visc: Viscosity::Constant(MU),
        wraps: case.periodic,
    };
    let markers = app.get_resource_ref::<IbmMarkers>().unwrap();
    let found = markers_sampled_by_rank(&sample, &*comm.0, &markers);
    let refused = matches!(found, Err(MarkerError::SamplePastGhosts { .. }));
    let what = format!("markers past the ghosts, {}", name(case));
    verdicts.check(if refused { 0.0 } else { 1.0 }, 0.0, what);
}

/// Moving everything along a periodic axis must not change the forces of a flow, whose
/// ghosts lag its cells by a stage.
fn check_shifted_flow(case: Case, verdicts: &mut Verdicts) {
    let forces = |shift: f64| {
        let app = run_flow(case, shift);
        let wall = *app.get_resource_ref::<WallForce>().unwrap();
        let marker = *app.get_resource_ref::<MarkerForce>().unwrap();
        [wall.pressure, wall.viscous, marker.pressure, marker.viscous]
    };
    let (inside, across) = (forces(0.0), forces(-0.5));
    let area = 2.0 * HALF * case.extent()[2].min(2.0 * HALF);
    let viscous = MU * 60.0 / DX * area;
    let worst = [P0 * area, viscous, P0 * area, viscous]
        .iter()
        .enumerate()
        .fold(0.0f64, |worst, (n, &scale)| worst.max(error(across[n], inside[n], scale)));
    let what = format!("flow, {}: across {across:.4?} inside {inside:.4?}", name(case));
    verdicts.check(worst, BAND, what);
}

#[test]
fn a_force_is_the_exact_force_of_the_fluid_on_every_rank() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut world = App::new();
    world.add_plugins(CommPlugin);
    let comm = world.get_resource_ref::<CommResource>().unwrap();
    let mut verdicts = Verdicts { comm: &*comm.0, failed: Vec::new() };
    for case in cases() {
        let app = run(case);
        check_wall_force(case, &app, &mut verdicts);
        if case.temperature(case.centre).is_some() {
            check_wall_heat(case, &app, &mut verdicts);
        }
        if case.shape.has_markers() {
            check_marker_force(case, &app, &mut verdicts);
        }
    }
    for shape in [Shape::Cylinder, Shape::Sphere, Shape::MovingCylinder, Shape::MovingBox] {
        for wrap in [Wrap::Halo, Wrap::Plugin] {
            let case = Case {
                place: "from inside to across",
                shape,
                flow: Flow::Uniform,
                centre: [0.5, 0.5, 4.0 * DX],
                grid: Grid::Cubes,
                layers: 8,
                periodic: [true, false, false],
                wrap,
                images: true,
            };
            check_shifted_flow(case, &mut verdicts);
        }
    }
    let failed = verdicts.failed;
    drop(comm);
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{} checks failed:\n{}", failed.len(), failed.join("\n"));
}
