//! Case `sphere`: the probe on a **curved immersed** wall, against Stokes flow.
//!
//! The reference, the exact wall quantities, the two arms and every pass band
//! are stated in `SPHERE-BANDS-DECLARED.md`, which was committed before this
//! file existed. In one line: creeping flow past a fixed sphere has closed-form
//! `τ_w`, `p_w` and total drag, so `stations_from_markers` + `probe_surface` on a
//! sphere can be checked against arithmetic rather than against another code.
//!
//! Arm A drives the probe from the analytic field (no interpolation, no mask) and
//! is gated. Arm B imposes the same field on a Cartesian mesh behind a
//! `SolidMask` and is reported — that is the real immersed configuration, and it
//! had never been measured here.

use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_ibm::{IbmMarker, IbmMarkers};
use cfd_state::{CfdState, PrimVar, SolidMask};
use cfd_surface::{
    probe_surface, stations_from_markers, MeshSampler, PressureRule, ProbeConfig, SurfaceLoads,
    ThermalModel, WallGradient, WallStations,
};
use field_core::{FieldData, FvMesh, UniformMesh, UniformMeshConfig, Vec3};

use crate::{observed_order, rel_l2};

// ─── The case, in SI ─────────────────────────────────────────────────────────
//
// A glycerine-style Stokes case rather than a gas one, for a numerical reason
// that matters: the wall-pressure *signal* is `3/2 μU/R`, and it is compared
// against a reference that carries `p∞`. With air-like μ the signal would be
// 1e-11 of `p∞` and the gauge pressure would have no significant digits left in
// f64. With μ = 1 Pa·s the signal is 150 Pa against `p∞ = 1e5 Pa`, so the gauge
// pressure keeps ~13 digits and the pressure ladder measures the rule rather
// than the subtraction. The flow is still genuinely creeping: with ρ from the
// ideal-gas law at `p∞, T∞` (1.161 kg/m³), `Re = ρUR/μ = 1.2e-2 ≪ 1`.

/// Sphere radius [m].
pub const R_SPHERE: f64 = 0.01;
/// Free-stream speed [m/s], along `+z`.
pub const U_INF: f64 = 1.0;
/// Dynamic viscosity [Pa·s] — constant, as the incompressible reference needs.
pub const MU: f64 = 1.0;
/// Far-field pressure [Pa] (a gauge: only `p − p∞` is physical in Stokes flow).
pub const P_INF: f64 = 1.0e5;
/// Far-field temperature [K].
pub const T_INF: f64 = 300.0;
/// Wall temperature [K] — colder than the gas, so `q_w > 0` (into the wall).
pub const T_WALL: f64 = 280.0;
const R_GAS: f64 = 287.058;

/// The published Stokes wall-shear coefficient: `τ_w = (3/2) μU sinθ / R`.
/// Lamb 1932 §337; Batchelor §4.9; Landau & Lifshitz §20.
pub const TAU_COEFF: f64 = 1.5;
/// The negative control's wrong coefficient (a 33 % error).
const TAU_COEFF_WRONG: f64 = 1.0;

/// Markers used for the per-station ladders. The drag gate runs its own ladder.
const N_MARKERS: usize = 2048;
/// Marker counts for the drag ladder; the gate is on the last one.
pub const DRAG_NS: [usize; 4] = [500, 2000, 8000, 20000];
/// Offset-scale ladder: `h₁ = R/m`, `h₂ = 2R/m`.
pub const ARM_A_MS: [usize; 6] = [8, 16, 32, 64, 128, 256];
/// Mesh ladder for arm B: cells per side over a `4R` cube.
pub const ARM_B_NS: [usize; 5] = [32, 48, 64, 96, 128];

// ── Declared bands (see SPHERE-BANDS-DECLARED.md) ───────────────────────────
pub const BAND_TAU_ORDER_1PT: f64 = 0.90;
pub const BAND_TAU_ORDER_2PT: f64 = 1.80;
pub const BAND_TAU_FINEST_2PT: f64 = 3.0e-4;
pub const BAND_Q_ORDER_1PT: f64 = 0.90;
pub const BAND_Q_ORDER_2PT: f64 = 1.80;
pub const BAND_SHEAR_DIRECTION_RAD: f64 = 1.0e-9;
pub const BAND_DRAG_REL: f64 = 1.0e-2;
pub const BAND_NEGATIVE_CONTROL: f64 = 0.05;

/// Exact Stokes flow past a sphere centred at the origin, stream along `+z`,
/// with the exact harmonic wall-temperature field superimposed.
pub struct StokesSphere {
    pub radius: f64,
    pub u_inf: f64,
    pub mu: f64,
    pub p_inf: f64,
    pub t_inf: f64,
    pub t_wall: f64,
}

impl Default for StokesSphere {
    fn default() -> Self {
        StokesSphere {
            radius: R_SPHERE,
            u_inf: U_INF,
            mu: MU,
            p_inf: P_INF,
            t_inf: T_INF,
            t_wall: T_WALL,
        }
    }
}

/// `r̂` and `θ̂` at `p`, with `r = |p|` and `cosθ = z/r`.
///
/// `θ̂ = (cosθ r̂ − ẑ)/sinθ`, which is unit because
/// `|cosθ r̂ − ẑ|² = 1 − cos²θ`. On the axis `sinθ = 0`, where `u_θ ≡ 0`, the
/// tangential direction is undefined and `θ̂` is returned as zero rather than as
/// an arbitrary choice.
fn spherical_basis(p: Vec3) -> (f64, f64, Vec3, Vec3) {
    let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
    let rhat = [p[0] / r, p[1] / r, p[2] / r];
    let cos_t = rhat[2];
    let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
    let that = if sin_t > 1.0e-14 {
        [
            cos_t * rhat[0] / sin_t,
            cos_t * rhat[1] / sin_t,
            (cos_t * rhat[2] - 1.0) / sin_t,
        ]
    } else {
        [0.0; 3]
    };
    (r, cos_t, rhat, that)
}

impl StokesSphere {
    /// Reynolds number on the sphere radius, from the far-field density.
    pub fn reynolds(&self) -> f64 {
        let rho = self.p_inf / (R_GAS * self.t_inf);
        rho * self.u_inf * self.radius / self.mu
    }

    /// Primitive state `(ρ, u, v, w, p, T)` at `point`, for `r ≥ R`.
    ///
    /// `ρ` is taken from the ideal-gas law at the local `p` and `T` so the triple
    /// is EOS-consistent — that matters for arm B, where it round-trips through
    /// `prim_to_cons`/`cons_to_prim`.
    pub fn prim(&self, point: Vec3) -> [f64; 6] {
        let (r, cos_t, rhat, that) = spherical_basis(point);
        let a = self.radius / r;
        let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
        let u_r = self.u_inf * cos_t * (1.0 - 1.5 * a + 0.5 * a * a * a);
        let u_t = -self.u_inf * sin_t * (1.0 - 0.75 * a - 0.25 * a * a * a);
        let vel = [
            u_r * rhat[0] + u_t * that[0],
            u_r * rhat[1] + u_t * that[1],
            u_r * rhat[2] + u_t * that[2],
        ];
        let p = self.p_inf - 1.5 * self.mu * self.u_inf * self.radius * cos_t / (r * r);
        // Exact harmonic T: T(R) = t_wall, T(∞) = t_inf, ∇²T = 0.
        let t = self.t_inf + (self.t_wall - self.t_inf) * a;
        [p / (R_GAS * t), vel[0], vel[1], vel[2], p, t]
    }

    /// Exact wall shear traction vector [Pa] at a surface point: magnitude
    /// `(3/2) μU sinθ / R`, direction `−θ̂` (downstream).
    pub fn tau_wall_vec(&self, surface_point: Vec3, coeff: f64) -> Vec3 {
        let (_, cos_t, _, that) = spherical_basis(surface_point);
        let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
        let m = coeff * self.mu * self.u_inf * sin_t / self.radius;
        [-m * that[0], -m * that[1], -m * that[2]]
    }

    /// Exact wall shear magnitude [Pa].
    pub fn tau_wall(&self, surface_point: Vec3, coeff: f64) -> f64 {
        let (_, cos_t, _, _) = spherical_basis(surface_point);
        let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
        coeff * self.mu * self.u_inf * sin_t / self.radius
    }

    /// Exact **gauge** wall pressure `p_w − p∞` [Pa].
    pub fn p_wall_gauge(&self, surface_point: Vec3) -> f64 {
        let (_, cos_t, _, _) = spherical_basis(surface_point);
        -1.5 * self.mu * self.u_inf * cos_t / self.radius
    }

    /// Exact wall heat flux [W/m²], positive into the wall, uniform over the
    /// sphere: `q_w = k_w (T∞ − T_w)/R`.
    pub fn q_wall(&self) -> f64 {
        ThermalModel::air().conductivity(self.mu) * (self.t_inf - self.t_wall) / self.radius
    }

    /// Stokes' drag law: total, viscous and form components [N], along `+z`.
    pub fn drag(&self) -> (f64, f64, f64) {
        let c = std::f64::consts::PI * self.mu * self.radius * self.u_inf;
        (6.0 * c, 4.0 * c, 2.0 * c)
    }
}

/// `n` equal-area markers on the sphere via the golden-angle spherical Fibonacci
/// lattice — the **same** layout `cfd_ibm::sphere::sphere_markers` builds
/// (that function is `pub(crate)`, so it cannot be called from an example; a
/// FOLLOWUP proposes exporting it). What is under test here is
/// `cfd_surface::stations_from_markers` and `probe_surface`, both of which take
/// the lattice as given.
pub fn fibonacci_markers(radius: f64, n: usize) -> IbmMarkers {
    let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    let area = 4.0 * std::f64::consts::PI * radius * radius / n as f64;
    let mut out = Vec::with_capacity(n);
    for m in 0..n {
        let zr = 1.0 - 2.0 * (m as f64 + 0.5) / n as f64;
        let rr = (1.0 - zr * zr).max(0.0).sqrt();
        let phi = golden * m as f64;
        let dir = [rr * phi.cos(), rr * phi.sin(), zr];
        out.push(IbmMarker {
            body_id: 0,
            position: [radius * dir[0], radius * dir[1], radius * dir[2]],
            normal: dir,
            area,
            wall_velocity: [0.0; 3],
        });
    }
    IbmMarkers { markers: out }
}

fn stations(radius: f64, n: usize, t_wall: Option<f64>) -> WallStations {
    stations_from_markers(&fibonacci_markers(radius, n), t_wall)
}

fn config(offsets: Vec<f64>, rule: PressureRule) -> ProbeConfig {
    ProbeConfig {
        gradient: WallGradient::from_offsets(offsets),
        pressure: rule,
        ..ProbeConfig::first_order(1.0, Viscosity::Constant(MU))
    }
}

/// Max angle [rad] between each measured shear vector and the exact direction,
/// measured as `|â × ê|` — i.e. `sin` of the angle, which for a small angle *is*
/// the angle.
///
/// **Not** `acos(â·ê)`, and that is not a style preference. For nearly parallel
/// unit vectors the dot product is `1 − O(θ²)`, so an `f64` dot product cannot
/// represent an angle below `√ε ≈ 1.5e-8` at all: `acos` of the nearest
/// representable neighbours of 1 returns 2.1e-8 and 2.98e-8 rad and nothing in
/// between. The first revision of this case used `acos(â·ê)` and measured
/// exactly 2.9802322387695312e-8 = `acos(1 − 2ε)` — the metric's own floor, bit
/// for bit, reported against a declared 1e-9 band that no correct code could
/// ever have met. The cross-product form is linear in the angle near zero and
/// resolves to round-off, so the band is now readable by the instrument that
/// reads it. See README §6b.
///
/// Stations on the axis (`sinθ → 0`) carry no shear direction at all and are
/// skipped; an angle there would measure the orientation of a zero vector.
fn max_direction_error(loads: &SurfaceLoads, s: &StokesSphere) -> f64 {
    let mut worst = 0.0f64;
    for l in &loads.loads {
        let ex = s.tau_wall_vec(l.position, TAU_COEFF);
        let em = (ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]).sqrt();
        let mm = l.shear_magnitude;
        // Skip the polar caps: there the exact shear is ~0 and its direction is
        // not defined, so an angle there would measure nothing.
        if em < 1.0e-3 * TAU_COEFF * s.mu * s.u_inf / s.radius || mm <= 0.0 {
            continue;
        }
        let a = [l.shear[0] / mm, l.shear[1] / mm, l.shear[2] / mm];
        let e = [ex[0] / em, ex[1] / em, ex[2] / em];
        let cross = [
            a[1] * e[2] - a[2] * e[1],
            a[2] * e[0] - a[0] * e[2],
            a[0] * e[1] - a[1] * e[0],
        ];
        let sin_a =
            (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        worst = worst.max(sin_a);
    }
    worst
}

/// One rung of arm A.
pub struct ArmARow {
    pub m: usize,
    pub h_over_r: f64,
    /// Relative L2 error of `|τ_w|`, by number of offsets (1, 2).
    pub tau_err: [f64; 2],
    /// The derived truncation prediction `4.33 (h/R)² × 0.7` for the 2-offset fit.
    pub tau_err_2pt_predicted: f64,
    /// Relative L2 error of the **gauge** wall pressure, by rule.
    pub p_err_nearest: f64,
    pub p_err_extrap: f64,
    /// Relative L2 error of `q_w`, by number of offsets (1, 2).
    pub q_err: [f64; 2],
    /// Max shear-direction error [rad], 2-offset fit.
    pub dir_err: f64,
    /// 2-offset `|τ_w|` judged against the wrong coefficient — negative control.
    pub tau_err_wrong: f64,
}

/// Arm A: the probe driven by the analytic field. No interpolation, no mask —
/// the error is the wall-normal fit's own, on a curved wall with
/// non-axis-aligned normals.
pub fn run_arm_a(s: &StokesSphere) -> Vec<ArmARow> {
    let st = stations(s.radius, N_MARKERS, Some(s.t_wall));
    let sampler = |p: Vec3| {
        let q = s.prim(p);
        Some(PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]))
    };
    let tau_exact: Vec<f64> =
        st.stations.iter().map(|x| s.tau_wall(x.position, TAU_COEFF)).collect();
    let tau_wrong: Vec<f64> =
        st.stations.iter().map(|x| s.tau_wall(x.position, TAU_COEFF_WRONG)).collect();
    let p_exact: Vec<f64> = st.stations.iter().map(|x| s.p_wall_gauge(x.position)).collect();
    let q_exact: Vec<f64> = vec![s.q_wall(); st.len()];

    let mut rows = Vec::new();
    for &m in &ARM_A_MS {
        let h = s.radius / m as f64;
        let mut tau_err = [f64::NAN; 2];
        let mut q_err = [f64::NAN; 2];
        let mut p_err_nearest = f64::NAN;
        let mut p_err_extrap = f64::NAN;
        let mut dir_err = f64::NAN;
        let mut tau_err_wrong = f64::NAN;
        for k in 1..=2usize {
            let offs: Vec<f64> = (1..=k).map(|i| h * i as f64).collect();
            let loads = probe_surface(&st, &sampler, &config(offs.clone(), PressureRule::NearestSample));
            assert_eq!(loads.n_missed, 0, "arm A missed stations at m={m}, k={k}");
            let tau: Vec<f64> = loads.loads.iter().map(|l| l.shear_magnitude).collect();
            let qw: Vec<f64> = loads.loads.iter().map(|l| l.heat_flux.expect("isothermal wall")).collect();
            tau_err[k - 1] = rel_l2(&tau, &tau_exact);
            q_err[k - 1] = rel_l2(&qw, &q_exact);
            if k == 2 {
                tau_err_wrong = rel_l2(&tau, &tau_wrong);
                dir_err = max_direction_error(&loads, s);
                let pn: Vec<f64> =
                    loads.loads.iter().map(|l| l.pressure - s.p_inf).collect();
                p_err_nearest = rel_l2(&pn, &p_exact);
                let le = probe_surface(&st, &sampler, &config(offs, PressureRule::LinearExtrapolate));
                let pe: Vec<f64> = le.loads.iter().map(|l| l.pressure - s.p_inf).collect();
                p_err_extrap = rel_l2(&pe, &p_exact);
            }
        }
        // The prediction derived in SPHERE-BANDS-DECLARED.md: 4.33 (h/R)^2,
        // scaled by RMS(sin)/max(sin) ≈ 0.7 for the L2-over-stations metric.
        let hr = h / s.radius;
        rows.push(ArmARow {
            m,
            h_over_r: hr,
            tau_err,
            tau_err_2pt_predicted: 4.3333333333333 * hr * hr * 0.7,
            p_err_nearest,
            p_err_extrap,
            q_err,
            dir_err,
            tau_err_wrong,
        });
    }
    rows
}

/// One rung of the drag ladder.
pub struct DragRow {
    pub n_markers: usize,
    pub total_rel: f64,
    pub viscous_rel: f64,
    pub form_rel: f64,
    /// Total drag error with `PressureRule::LinearExtrapolate` instead of
    /// `NearestSample`. REPORTED: the gate is on the crate's *default* rule.
    pub total_rel_extrap: f64,
    /// Form-drag error with `LinearExtrapolate`.
    pub form_rel_extrap: f64,
    /// `|Σ n̂ A| / 4πR²` — the lattice's closure error, which is what limits the
    /// form-drag integral.
    pub closure: f64,
}

/// The integral check: Stokes' drag law from the probe's own hand-off records.
///
/// The form drag is taken **gauge-corrected**, `Σ −(p − p∞) n̂ A`, because only
/// `p − p∞` is physical in Stokes flow and because `p∞ Σ n̂ A` is 1e5 Pa times
/// the lattice's closure error — a term that has nothing to do with the wall
/// pressure and would swamp a 150 Pa signal. `SurfaceLoads::pressure_force`
/// uses the absolute pressure, correctly for a closed body in a compressible
/// run; a FOLLOWUP proposes a gauge-referenced sibling.
pub fn run_drag(s: &StokesSphere) -> Vec<DragRow> {
    let (f_tot, f_visc, f_form) = s.drag();
    let sampler = |p: Vec3| {
        let q = s.prim(p);
        Some(PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]))
    };
    let h = s.radius / *ARM_A_MS.last().unwrap() as f64;
    let cfg = config(vec![h, 2.0 * h], PressureRule::NearestSample);
    let cfg_ex = config(vec![h, 2.0 * h], PressureRule::LinearExtrapolate);
    // `Σ −(p − p∞) n̂ A` over a marker set.
    let form_of = |loads: &SurfaceLoads| -> f64 {
        loads
            .loads
            .iter()
            .map(|l| -(l.pressure - s.p_inf) * l.normal[2] * l.area)
            .sum()
    };
    let mut rows = Vec::new();
    for &n in &DRAG_NS {
        let st = stations(s.radius, n, None);
        let loads = probe_surface(&st, &sampler, &cfg);
        assert_eq!(loads.n_missed, 0, "drag ladder missed stations at n={n}");
        let visc = loads.viscous_force()[2];
        let form = form_of(&loads);
        let form_ex = form_of(&probe_surface(&st, &sampler, &cfg_ex));
        let mut closure = [0.0f64; 3];
        for l in &loads.loads {
            for (c, nd) in closure.iter_mut().zip(&l.normal) {
                *c += nd * l.area;
            }
        }
        let cl = (closure[0] * closure[0] + closure[1] * closure[1] + closure[2] * closure[2])
            .sqrt()
            / (4.0 * std::f64::consts::PI * s.radius * s.radius);
        rows.push(DragRow {
            n_markers: n,
            total_rel: ((visc + form) / f_tot - 1.0).abs(),
            viscous_rel: (visc / f_visc - 1.0).abs(),
            form_rel: (form / f_form - 1.0).abs(),
            total_rel_extrap: ((visc + form_ex) / f_tot - 1.0).abs(),
            form_rel_extrap: (form_ex / f_form - 1.0).abs(),
            closure: cl,
        });
    }
    rows
}

/// One rung of arm B.
pub struct ArmBRow {
    pub n_cells: usize,
    pub h_cell_over_r: f64,
    pub tau_err: [f64; 2],
    pub p_err_nearest: f64,
    pub q_err: [f64; 2],
    pub n_missed: usize,
}

/// Build a `4R` cube mesh with `n` cells per side, fill `CfdState` with the exact
/// Stokes state wherever `r > R`, and mark `r ≤ R` solid.
///
/// Cells inside the sphere are left at the far-field state *and* flagged solid;
/// the trilinear sampler skips solid cells and renormalises the remaining
/// weights, which is exactly what `cfd_ibm`'s image-point sampling does, so the
/// value stored there is never read. Flagging them is what makes arm B the real
/// immersed configuration rather than a smooth-field interpolation test.
fn mesh_with_field(s: &StokesSphere, n: usize) -> (UniformMesh, CfdState, SolidMask) {
    let l = 4.0 * s.radius;
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: n,
        ny: n,
        nz: n,
        ng: 2,
        bounds_lo: [-0.5 * l, -0.5 * l, -0.5 * l],
        bounds_hi: [0.5 * l, 0.5 * l, 0.5 * l],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let eos = IdealGas::air();
    let mut state = CfdState::default();
    state.resize(mesh.n_cells_total());
    let mut solid = vec![false; mesh.n_cells_total()];
    let far = PrimVar::new(
        s.p_inf / (R_GAS * s.t_inf),
        0.0,
        0.0,
        s.u_inf,
        s.p_inf,
        s.t_inf,
    );
    // Zipped rather than indexed by a range: the repo's clippy gate runs with
    // `-D warnings`, and `needless_range_loop` fires on `solid[cell]`. Both
    // vectors are exactly `n_cells_total` long (one from `vec![]`, one from
    // `resize`), so the zip covers every cell, and the arithmetic per cell is
    // unchanged.
    for (cell, (solid_c, u_c)) in solid.iter_mut().zip(state.u.iter_mut()).enumerate() {
        let c = mesh.cell_centroid(cell);
        let r = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        if r <= s.radius {
            *solid_c = true;
            *u_c = eos.prim_to_cons(&far);
        } else {
            let q = s.prim(c);
            *u_c = eos.prim_to_cons(&PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]));
        }
    }
    (mesh, state, SolidMask { solid })
}

/// Arm B: the same exact field through `MeshSampler`, behind a staircase
/// `SolidMask`. REPORTED, not gated — see `SPHERE-BANDS-DECLARED.md`.
pub fn run_arm_b(s: &StokesSphere) -> Vec<ArmBRow> {
    let st = stations(s.radius, N_MARKERS, Some(s.t_wall));
    let tau_exact: Vec<f64> =
        st.stations.iter().map(|x| s.tau_wall(x.position, TAU_COEFF)).collect();
    let p_exact: Vec<f64> = st.stations.iter().map(|x| s.p_wall_gauge(x.position)).collect();
    let q_exact: Vec<f64> = vec![s.q_wall(); st.len()];
    let eos = IdealGas::air();

    let mut rows = Vec::new();
    for &n in &ARM_B_NS {
        let (mesh, state, mask) = mesh_with_field(s, n);
        let sampler = MeshSampler { mesh: &mesh, state: &state, mask: Some(&mask), eos: &eos };
        let hc = 4.0 * s.radius / n as f64;
        let mut tau_err = [f64::NAN; 2];
        let mut q_err = [f64::NAN; 2];
        let mut p_err_nearest = f64::NAN;
        let mut n_missed = 0usize;
        for k in 1..=2usize {
            let offs: Vec<f64> = (1..=k).map(|i| hc * i as f64).collect();
            let loads = probe_surface(&st, &sampler, &config(offs, PressureRule::NearestSample));
            let tau: Vec<f64> = loads.loads.iter().map(|l| l.shear_magnitude).collect();
            let ex: Vec<f64> = loads
                .loads
                .iter()
                .map(|l| s.tau_wall(l.position, TAU_COEFF))
                .collect();
            let qw: Vec<f64> =
                loads.loads.iter().map(|l| l.heat_flux.unwrap_or(f64::NAN)).collect();
            let qe: Vec<f64> = vec![s.q_wall(); qw.len()];
            tau_err[k - 1] = if loads.loads.len() == st.len() {
                rel_l2(&tau, &tau_exact)
            } else {
                rel_l2(&tau, &ex)
            };
            q_err[k - 1] = if loads.loads.len() == st.len() {
                rel_l2(&qw, &q_exact)
            } else {
                rel_l2(&qw, &qe)
            };
            if k == 2 {
                n_missed = loads.n_missed;
                let pn: Vec<f64> = loads.loads.iter().map(|l| l.pressure - s.p_inf).collect();
                let pe: Vec<f64> = if loads.loads.len() == st.len() {
                    p_exact.clone()
                } else {
                    loads.loads.iter().map(|l| s.p_wall_gauge(l.position)).collect()
                };
                p_err_nearest = rel_l2(&pn, &pe);
            }
        }
        rows.push(ArmBRow { n_cells: n, h_cell_over_r: hc / s.radius, tau_err, q_err, p_err_nearest, n_missed });
    }
    rows
}

/// Observed order of a column of arm A, against the refinement parameter `m`.
pub fn arm_a_order(rows: &[ArmARow], f: impl Fn(&ArmARow) -> f64) -> f64 {
    let ms: Vec<usize> = rows.iter().map(|r| r.m).collect();
    let es: Vec<f64> = rows.iter().map(f).collect();
    observed_order(&ms, &es)
}

/// Observed order of a column of arm B, against cells per side.
pub fn arm_b_order(rows: &[ArmBRow], f: impl Fn(&ArmBRow) -> f64) -> f64 {
    let ns: Vec<usize> = rows.iter().map(|r| r.n_cells).collect();
    let es: Vec<f64> = rows.iter().map(f).collect();
    observed_order(&ns, &es)
}
