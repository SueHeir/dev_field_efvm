//! Reconstruction at the faces between a coarse cell and its four finer neighbours.
//!
//! The mesh is a small grid with some cells split into eight, and the tests read
//! the states that reach the Riemann solver.

use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use field_core::{
    register_field_data, CartesianMesh, CommPlugin, Face, FieldRegistry, FieldRegistryPlugin,
    FvMesh, HaloPlan, Vec3,
};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_riemann::RiemannFlux;
use field_efvm_solver::{
    add_guarded_muscl_systems, add_muscl_systems, IdealGasPlugin, PositivityClip,
    ReconstructVars, ReconstructionConfig, RiemannFluxResource, SlopeLimiter,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;

/// Coarse cells per axis. Only the inner ones are owned; all others act as ghosts.
const N: usize = 6;

struct Octree {
    centre: Vec<Vec3>,
    width: Vec<Vec3>,
    local: Vec<bool>,
    neighbours: Vec<[Vec<usize>; 6]>,
    /// Owner, other, the finer of the two, and the axis and sign from the finer cell.
    faces: Vec<(usize, usize, usize, usize, f64)>,
    halo: HaloPlan,
}

impl Octree {
    fn new(origin: Vec3, width: Vec3, split: &[[usize; 3]]) -> Self {
        // Positions in quarters of a coarse cell are exact integers.
        let mut cells: Vec<([usize; 3], usize)> = Vec::new();
        for i in 0..N * N * N {
            let at = [i / (N * N), i / N % N, i % N];
            if split.contains(&at) {
                for child in 0..8 {
                    let part = [child >> 2, child >> 1 & 1, child & 1];
                    cells.push(([0, 1, 2].map(|a| 4 * at[a] + 2 * part[a] + 1), 1));
                }
            } else {
                cells.push((at.map(|a| 4 * a + 2), 2));
            }
        }
        let half = |c: usize| cells[c].1;
        let mut owner_of = HashMap::new();
        for (c, (mid, h)) in cells.iter().enumerate() {
            for i in 0..h * h * h {
                let part = [i / (h * h), i / h % h, i % h];
                owner_of.insert([0, 1, 2].map(|a| (mid[a] - h) / 2 + part[a]), c);
            }
        }
        let (mut neighbours, mut faces) = (Vec::new(), Vec::new());
        let local: Vec<bool> = cells
            .iter()
            .map(|(mid, _)| mid.iter().all(|&m| m > 4 && m < 4 * (N - 1)))
            .collect();
        for (c, &(mid, h)) in cells.iter().enumerate() {
            let mut sides: [Vec<usize>; 6] = Default::default();
            for (dir, side) in sides.iter_mut().enumerate() {
                let (axis, hi) = (dir / 2, dir % 2 == 1);
                for i in 0..h * h {
                    let mut at = [0, 1, 2].map(|a| (mid[a] - h) / 2);
                    at[(axis + 1) % 3] += i / h;
                    at[(axis + 2) % 3] += i % h;
                    at[axis] = if hi { at[axis] + h } else { at[axis].wrapping_sub(1) };
                    if let Some(&other) = owner_of.get(&at) {
                        if !side.contains(&other) {
                            side.push(other);
                        }
                    }
                }
                for &other in side.iter().filter(|&&o| local[c] || local[o]) {
                    // The finer cell emits the face, or the lower index between equals.
                    if h < half(other) || (h == half(other) && c < other) {
                        let (owner, far) = if local[c] { (c, other) } else { (other, c) };
                        faces.push((owner, far, c, axis, if hi { 1.0 } else { -1.0 }));
                    }
                }
            }
            if !local[c] {
                sides = Default::default();
            }
            neighbours.push(sides);
        }
        Self {
            centre: cells
                .iter()
                .map(|(mid, _)| [0, 1, 2].map(|a| origin[a] + 0.25 * mid[a] as f64 * width[a]))
                .collect(),
            width: cells
                .iter()
                .map(|(_, h)| width.map(|w| 0.5 * *h as f64 * w))
                .collect(),
            local,
            neighbours,
            faces,
            halo: HaloPlan::empty(),
        }
    }
}

impl FvMesh for Octree {
    fn n_local_cells(&self) -> usize {
        self.local.iter().filter(|&&l| l).count()
    }
    fn n_cells_total(&self) -> usize {
        self.centre.len()
    }
    fn is_local_cell(&self, c: usize) -> bool {
        self.local[c]
    }
    fn cell_volume(&self, c: usize) -> f64 {
        self.width[c].iter().product()
    }
    fn cell_centroid(&self, c: usize) -> Vec3 {
        self.centre[c]
    }
    fn for_each_face(&self, f: &mut dyn FnMut(&Face)) {
        for &(owner, other, near, axis, sign) in &self.faces {
            let w = self.width[near];
            let mut centroid = self.centre[near];
            centroid[axis] += 0.5 * sign * w[axis];
            let mut area_normal = [0.0; 3];
            let outward = if owner == near { sign } else { -sign };
            area_normal[axis] = outward * w[(axis + 1) % 3] * w[(axis + 2) % 3];
            f(&Face { owner, other, area_normal, centroid, patch: None });
        }
    }
    fn halo_plan(&self) -> &HaloPlan {
        &self.halo
    }
}

impl CartesianMesh for Octree {
    fn axis_neighbors(&self, c: usize, axis: usize, hi: bool) -> &[usize] {
        &self.neighbours[c][2 * axis + usize::from(hi)]
    }
}

/// Keeps the states of each face in the order of `for_each_face`.
#[derive(Default)]
struct Recorder(Mutex<Vec<(ConsVar, ConsVar)>>);

impl RiemannFlux for Recorder {
    fn flux(&self, _: &ConsVar, _: &ConsVar, _: &dyn Eos, _: usize) -> ConsVar {
        unreachable!("the face loop passes a normal")
    }
    fn flux_normal(&self, left: &ConsVar, right: &ConsVar, _: &dyn Eos, _: Vec3) -> ConsVar {
        self.0.lock().unwrap().push((*left, *right));
        ConsVar::ZERO
    }
}

/// Adds the mesh and a gas state of its size.
struct MeshAndGas(Mutex<Option<Octree>>);

impl Plugin for MeshAndGas {
    fn build(&self, app: &mut App) {
        app.add_resource(self.0.lock().unwrap().take().unwrap());
        register_field_data!(app, CfdState::default());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh", "field_efvm_state"]
    }
}

/// The owner and other states of each face for the gas `u(centre)`.
fn face_states(
    mesh: Octree,
    recon: ReconstructionConfig,
    limiter: SlopeLimiter,
    guard: bool,
    u: impl Fn(usize, Vec3) -> ConsVar,
) -> (App, Vec<(ConsVar, ConsVar)>) {
    let cells: Vec<ConsVar> = (0..mesh.n_cells_total()).map(|c| u(c, mesh.centre[c])).collect();
    let recorder = Arc::new(Recorder::default());
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(IdealGasPlugin)
        .add_plugins(MeshAndGas(Mutex::new(Some(mesh))))
        .add_resource(RiemannFluxResource(recorder.clone()))
        .add_resource(limiter);
    if guard {
        add_guarded_muscl_systems::<Octree>(&mut app, recon);
    } else {
        add_muscl_systems::<Octree>(&mut app, recon);
    }
    app.prepare();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        field_core::FieldData::resize(&mut *state, cells.len());
        state.u = cells;
    }
    app.run();
    let states = std::mem::take(&mut *recorder.0.lock().unwrap());
    (app, states)
}

fn gas(rho: f64) -> ConsVar {
    ConsVar::new(rho, 0.0, 0.0, 0.0, 2.5)
}

/// Every slope choice; the clip may not act on the fields of these tests.
fn schemes() -> Vec<(ReconstructionConfig, SlopeLimiter)> {
    let all = [
        ReconstructVars::Conserved,
        ReconstructVars::Primitive,
        ReconstructVars::Characteristic,
    ];
    let mut out = Vec::new();
    for limiter in [SlopeLimiter::Minmod, SlopeLimiter::MonotonizedCentral] {
        out.push((ReconstructionConfig::unlimited(), limiter));
        out.extend(all.map(|vars| {
            (ReconstructionConfig { vars, clip: PositivityClip::on() }, limiter)
        }));
    }
    out
}

/// Split cells that leave coarse cells with finer neighbours on one, two and three sides.
const SPLIT: [[usize; 3]; 4] = [[2, 2, 2], [3, 2, 2], [2, 3, 3], [3, 3, 2]];

/// Largest error of a linear density at the faces between unequal cells and at all others,
/// relative to its change over one coarse cell.
fn linear_error(origin: Vec3, width: Vec3, slope: Vec3) -> [f64; 2] {
    let mut worst = [0.0f64; 2];
    for (recon, limiter) in schemes() {
        let mesh = Octree::new(origin, width, &SPLIT);
        let mid = [0, 1, 2].map(|a| origin[a] + 0.5 * N as f64 * width[a]);
        // `slope` is the change over one coarse cell.
        let rho = move |x: Vec3| {
            2.0 + (0..3).map(|a| slope[a] * ((x[a] - mid[a]) / width[a])).sum::<f64>()
        };
        let (app, states) = face_states(mesh, recon, limiter, false, |_, x| gas(rho(x)));
        let mesh = app.get_resource_ref::<Octree>().unwrap();
        let mut at = 0;
        mesh.for_each_face(&mut |f| {
            let (left, right) = states[at];
            at += 1;
            let hanging = mesh.width[f.owner] != mesh.width[f.other];
            for (c, u) in [(f.owner, left), (f.other, right)] {
                if mesh.local[c] {
                    let error = (u.rho - rho(f.centroid)).abs();
                    let worst = &mut worst[usize::from(!hanging)];
                    *worst = worst.max(error);
                }
            }
        });
        assert_eq!(at, states.len());
    }
    worst
}

#[test]
fn a_gradient_along_the_seam_is_exact_at_hanging_faces() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let [hanging, _] = linear_error([0.0; 3], [1.0; 3], [0.0, 0.09, 0.0]);
    assert!(hanging < 1e-14, "error {hanging:e}");
}

#[test]
fn any_linear_density_is_exact_at_every_face() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for slope in [[0.1, 0.0, 0.0], [0.1, 0.07, -0.04], [-0.02, 0.1, 0.05]] {
        let worst = linear_error([0.0; 3], [1.0, 0.5, 0.25], slope);
        assert!(worst.iter().all(|e| *e < 1e-14), "{slope:?}: {worst:?}");
    }
}

#[test]
fn a_mesh_of_small_cells_far_from_the_origin_is_exact() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for width in [[5e-4; 3], [5e-4, 3.1e-4, 7.3e-4]] {
        let origin = [1000.0, -1000.0, 1000.1];
        let worst = linear_error(origin, width, [0.1, 0.07, -0.04]);
        // The coordinates themselves are rounded to 1e-13 of 3e-4.
        assert!(worst.iter().all(|e| *e < 1e-9), "{width:?}: {worst:?}");
    }
}

#[test]
fn the_clip_and_the_guard_keep_the_real_face_points_positive() {
    let _mpi = cfd_test_harness::serialize_mpi();
    // All cells have a positive pressure, and so have the middles of the coarse cell's sides. Toward
    // the finer cells the energy falls, and along the seam the momentum rises: only where both
    // add up, at the real face points, the energy is less than the kinetic part.
    let centre = [2.5; 3];
    let cell = |x: Vec3| {
        let d = [0, 1, 2].map(|a| x[a] - centre[a]);
        let (momentum, energy) = if d == [0.0; 3] {
            (1.0, 0.7)
        } else if d[0] == 0.0 && (d[1] == 0.0 || d[2] == 0.0) {
            (1.0 + 0.3 * (d[1] + d[2]).clamp(-1.0, 1.0), 1.0)
        } else {
            (0.9, 0.7 - 0.24 * d[0].clamp(-1.0, 0.75))
        };
        ConsVar::new(1.0, momentum, 0.0, 0.0, energy)
    };
    let eos = IdealGas::air();
    let run = |clip, guard| {
        let mesh = Octree::new([0.0; 3], [1.0; 3], &[[3, 2, 2]]);
        assert!(mesh.centre.iter().all(|&x| eos.pressure(&cell(x)) > 0.0));
        let recon = ReconstructionConfig { vars: ReconstructVars::Conserved, clip };
        let limiter = SlopeLimiter::MonotonizedCentral;
        let (app, states) = face_states(mesh, recon, limiter, guard, |_, x| cell(x));
        let mesh = app.get_resource_ref::<Octree>().unwrap();
        let (mut least, mut at) = ([f64::INFINITY; 2], 0);
        mesh.for_each_face(&mut |f| {
            let hanging = usize::from(mesh.width[f.owner] != mesh.width[f.other]);
            for (c, u) in [(f.owner, states[at].0), (f.other, states[at].1)] {
                if mesh.centre[c] == centre {
                    least[hanging] = least[hanging].min(eos.pressure(&u));
                }
            }
            at += 1;
        });
        least
    };
    let [plain, hanging] = run(PositivityClip::off(), false);
    assert!(plain > 0.0 && hanging < 0.0, "the case tests nothing: {plain}, {hanging}");
    let clip = PositivityClip::on();
    let floor = clip.p_frac * eos.pressure(&cell(centre));
    let clipped = run(clip, false);
    assert!(clipped.iter().all(|&p| p >= floor), "pressures {clipped:?} at the faces");
    let guarded = run(PositivityClip::off(), true);
    assert!(guarded.iter().all(|&p| p > 0.0), "pressures {guarded:?} with the older guard");
}

/// The face states of every cell beside a seam stay within the range of the cell and its face
/// neighbours, in the variables that are reconstructed. Returns the largest excess.
fn excess(split: &[[usize; 3]], scheme: Scheme, gas_at: impl Fn(Vec3) -> PrimVar) -> f64 {
    let (recon, limiter, guard) = scheme;
    let eos = IdealGas::air();
    let parts = |u: &ConsVar| match recon.vars {
        ReconstructVars::Conserved => [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e],
        _ => {
            let w = eos.cons_to_prim(u);
            [w.rho, w.u, w.v, w.w, w.p]
        }
    };
    let mesh = Octree::new([0.0; 3], [1.0; 3], split);
    let cells: Vec<_> = mesh.centre.iter().map(|&x| eos.prim_to_cons(&gas_at(x))).collect();
    let (app, states) = face_states(mesh, recon, limiter, guard, |c, _| cells[c]);
    let mesh = app.get_resource_ref::<Octree>().unwrap();
    let (mut worst, mut at) = (0.0f64, 0);
    mesh.for_each_face(&mut |f| {
        for (c, face) in [(f.owner, states[at].0), (f.other, states[at].1)] {
            let around: Vec<_> = mesh.neighbours[c].iter().flatten().copied().collect();
            if !mesh.local[c] || around.iter().all(|&n| mesh.width[n] == mesh.width[c]) {
                continue;
            }
            for (k, value) in parts(&face).into_iter().enumerate() {
                let range = around.iter().chain([&c]).map(|&n| parts(&cells[n])[k]);
                let (low, high) = range.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                    (a.min(v), b.max(v))
                });
                worst = worst.max(value - high).max(low - value);
            }
        }
        at += 1;
    });
    worst
}

/// Slope variables and clip, limiter, and whether the older guard runs.
type Scheme = (ReconstructionConfig, SlopeLimiter, bool);

/// The fields and meshes of one scheme that break the range, each with its excess.
fn unbounded(scheme: Scheme) -> Vec<String> {
    let band: Vec<[usize; 3]> = (0..N * N).map(|i| [3, i / N, i % N]).collect();
    let high = PrimVar::new(1.9, 0.6, -0.4, 0.3, 2.2, 0.0);
    let low = PrimVar::new(1.0, -0.2, 0.1, 0.0, 1.0, 0.0);
    let between = |t: f64| {
        let mix = |a: f64, b: f64| a + t * (b - a);
        PrimVar::new(
            mix(low.rho, high.rho),
            mix(low.u, high.u),
            mix(low.v, high.v),
            mix(low.w, high.w),
            mix(low.p, high.p),
            0.0,
        )
    };
    let mut out = Vec::new();
    for (mesh, split) in [("band", &band[..]), ("corners", &SPLIT[..])] {
        // Steps normal to a seam, in two and in three directions, sharp and smeared.
        for (name, normal) in [
            ("straight", [1.0, 0.0, 0.0]),
            ("two directions", [0.8, 0.6, 0.0]),
            ("three directions", [0.7, 0.55, -0.45]),
        ] {
            for width in [1e-9, 1.3] {
                let mut worst = 0.0f64;
                for shift in 0..24 {
                    for sign in [1.0, -1.0] {
                        let step = |x: Vec3| {
                            let along: f64 = (0..3).map(|a| normal[a] * (x[a] - 3.0)).sum();
                            let d = sign * (along - 2.0 + 0.17 * shift as f64) / width;
                            between(0.5 + 0.5 * d.clamp(-1.0, 1.0))
                        };
                        worst = worst.max(excess(split, scheme, step));
                    }
                }
                if worst > 1e-14 {
                    out.push(format!("{mesh}, {name} step of width {width}: {worst:.1e}"));
                }
            }
        }
        let mut worst = 0.0f64;
        for seed in 0..40u64 {
            worst = worst.max(excess(split, scheme, |x| {
                let mut h = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
                for a in x {
                    h = (h ^ (a * 64.0) as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                    h ^= h >> 29;
                }
                between((h % 5) as f64 / 4.0)
            }));
        }
        if worst > 1e-14 {
            out.push(format!("{mesh}, random cells: {worst:.1e}"));
        }
    }
    out
}

#[test]
fn face_states_beside_a_seam_stay_within_the_range_of_the_neighbours() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut failed = Vec::new();
    let guarded = [SlopeLimiter::Minmod, SlopeLimiter::MonotonizedCentral]
        .map(|limiter| (ReconstructionConfig::unlimited(), limiter, true));
    for scheme in schemes().into_iter().map(|(r, l)| (r, l, false)).chain(guarded) {
        let (recon, limiter, guard) = scheme;
        for case in unbounded(scheme) {
            failed.push(format!("{} {limiter:?} guard {guard}: {case}", recon.label()));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
