//! **`bench_viscous_analytic`: steady planar Couette flow between two no-slip
//! walls in relative motion.**
//!
//! Two parallel no-slip walls a distance `H` apart in relative motion: the lower
//! wall at rest, the upper translating in its own plane at `U`. For steady,
//! fully developed, constant-property, incompressible flow with
//! `∂/∂x = ∂/∂z = 0`, `v = w = 0` and `dp/dx = 0`, the momentum equation reduces
//! to `μ d²u/dy² = 0` and the no-slip conditions `u(0) = 0`, `u(H) = U` give
//!
//! ```text
//!   u(y) = U y / H                                                  (Bib7)
//!   σ_xy(y) = μ du/dy = μ U / H   — the same at every y, both walls included
//! ```
//!
//! `(Bib7)` is the equation number in C. E. Brennen, *An Internet Book on Fluid
//! Dynamics*, section "Couette and Planar Poiseuille Flow", which was read in
//! full here; the stress statement and its sign convention are Oxford B5.3
//! *Viscous Flow* lecture notes §1.10.2, also read in full. See README Sec. 2
//! for the full provenance, including what could **not** be obtained (White,
//! *Viscous Fluid Flow*; Schlichting, *Boundary-Layer Theory*).
//!
//! This is the gate that pins the **sign and magnitude of the x-momentum
//! viscous flux at a wall**, which every entry-heating result this repo will
//! produce rests on. Two modes:
//!
//! * `--mode exact` seeds the *exact* profile and takes exactly one substep.
//!   Nothing is time-integrated. In the `PostFlux` phase the run captures the
//!   whole wall-normal column **including the BC-filled ghost cells**, the
//!   x-momentum RHS, and `τ_xy` at every `y` face of the column — the last
//!   from `cfd_solver::viscous_face_flux` on states from
//!   `cfd_solver::viscous_cell_states`, i.e. the solver's own two public
//!   entry points, which is what makes `τ⁻_0` the solver's viscous flux
//!   rather than a post-hoc finite difference on the interior profile. The
//!   whole case is then built a second time with `viscous: false` on a
//!   bit-identical state; the difference of the two captured RHS fields *is*
//!   `viscous_system`'s contribution, and gate **B5** requires the probe's own
//!   flux difference `[τ⁺_j − τ⁻_j]/Δy_j` to reproduce it — which is what
//!   proves the probe assembled the operator the way `assemble_viscous` does.
//! * `--mode relax` starts from rest and relaxes to steady state, so the same
//!   numbers are also produced by the full solver loop.
//!
//! **No temperature or wall-heat-flux gate anywhere in this file**, by design
//! (README Sec. 6): `NoSlipWall` is adiabatic, this repo has no isothermal
//! wall, and without one the Couette recovery temperature has no reference.

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{
    axis_centre_coords, viscous_cell_states, viscous_face_flux, CfdStatePlugin, FluxPlugin,
    IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

#[path = "common.rs"]
mod common;
use common::{
    arg_f64, arg_str, arg_usize, assert_reduces_to_noslip, jarr, provenance, write_json,
    MovingNoSlipWall,
};

// ── Case constants ──────────────────────────────────────────────────────────

const H: f64 = 1.0; // wall separation [m]
const RHO0: f64 = 1.0; // [kg/m³]
const T0: f64 = 300.0; // [K]
const MU: f64 = 1.0; // constant dynamic viscosity [Pa·s] ⇒ ν = 1 m²/s
const U_WALL: f64 = 1.0e-3; // upper-wall speed [m/s] ⇒ M = 2.88e-6

const NX: usize = 3;
const NZ: usize = 1;
const NG: usize = 2;
const CFL: f64 = 0.3;

/// Exact shear stress `σ_xy = μ U / H` [Pa], constant in `y` (Brennen; Oxford
/// §1.10.2). Positive for `U > 0`: the fluid above any layer drags the fluid
/// below it forward.
const TAU_EXACT: f64 = MU * U_WALL / H;

/// Slowest viscous relaxation mode of Couette start-up from rest,
/// `τ_relax = H²/(π² ν)` — the `n = 1` term of the Fourier series
/// `u = Uy/H − Σ (2U/nπ)(−1)^{n+1} sin(nπy/H) e^{−n²π²νt/H²}`. The `relax` run
/// goes to `tau_mult · τ_relax`, so the remaining transient is bounded by
/// `(2/π)·exp(−tau_mult)·U` and is reported alongside the measured error rather
/// than assumed negligible.
fn tau_relax() -> f64 {
    H * H / (std::f64::consts::PI.powi(2) * (MU / RHO0))
}

fn exact_u(y: f64) -> f64 {
    U_WALL * y / H
}

// ── Column probe: the state the viscous stencil saw, and the RHS it produced ─

/// Captured once per substep (overwritten), in the `PostFlux` phase — i.e.
/// after `Boundary` has filled the ghost layers and after `flux_system`
/// (inviscid) and `viscous_system` have both accumulated into `CfdState::rhs`,
/// but **before** the `Update` phase touches `CfdState::u`. So `u_raw` below is
/// exactly the velocity field the viscous stencil differenced, ghosts included,
/// and `rhs_rho_u` is exactly what it wrote.
///
/// When `heavy` is set, the same capture also evaluates
/// `cfd_solver::viscous_cell_states` and `cfd_solver::viscous_face_flux` on
/// that very state — the solver's **own** two public entry points, with the
/// same arguments `cfd_solver::assemble_viscous` passes them — and stores
/// `τ_{x,y}` for every `y` face of the column in `face_tau`. That is the wall
/// shear this benchmark gates: not a finite difference written here, but the
/// number the shipped operator formed. `pred_rhs` is the same flux pair divided
/// by the cell thickness, i.e. the operator's own RHS assembly, which gate
/// **B5** compares against the measured viscous RHS.
///
/// `heavy` is off during the `relax` ladder's millions of substeps (it is an
/// extra full-mesh gradient pass) and switched on for one final substep, so the
/// read costs one pass instead of one per step.
#[derive(Clone, Default)]
struct ColumnProbe {
    /// Evaluate the solver's viscous face flux on this capture.
    heavy: bool,
    /// `y` of the `nj + 1` y-faces of the column, lowest first.
    face_y: Vec<f64>,
    /// `τ_{x,y}` through each of them, from `cfd_solver::viscous_face_flux`.
    face_tau: Vec<f64>,
    /// `[τ⁺_j − τ⁻_j]/Δy_j` per owned cell: the solver's own RHS assembly.
    pred_rhs: Vec<f64>,
    /// `y` of every raw cell in the probe column, ghost layers included.
    y_raw: Vec<f64>,
    /// x-velocity of every raw cell, ghost layers included.
    u_raw: Vec<f64>,
    /// temperature of every raw cell.
    t_raw: Vec<f64>,
    /// x-momentum RHS of the owned cells (`j = 0..nj`).
    rhs_rho_u: Vec<f64>,
    /// y-momentum RHS of the owned cells — must stay at round-off.
    rhs_rho_v: Vec<f64>,
    /// Number of ghost layers, so the owned range inside `*_raw` is known.
    ng: usize,
    captures: u64,
}

impl ColumnProbe {
    /// Raw index of owned cell `j`.
    fn jr(&self, j: usize) -> usize {
        j + self.ng
    }
    fn n_owned(&self) -> usize {
        self.rhs_rho_u.len()
    }
}

fn column_probe_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    mut probe: ResMut<ColumnProbe>,
) {
    let state = reg.expect::<CfdState>("CfdState not registered");
    let [_, nj, _] = mesh.dims();
    let ng = mesh.n_ghost();
    let (ir, kr) = (NX / 2 + ng, NZ / 2 + ng);
    let n_raw = nj + 2 * ng;

    probe.y_raw.clear();
    probe.u_raw.clear();
    probe.t_raw.clear();
    probe.rhs_rho_u.clear();
    probe.rhs_rho_v.clear();
    probe.ng = ng;
    for jr in 0..n_raw {
        let c = mesh.idx_raw(ir, jr, kr);
        probe.y_raw.push(mesh.cell_centroid(c)[1]);
        probe.u_raw.push(state.u[c].rho_u / state.u[c].rho);
        probe.t_raw.push(gas.cons_to_prim(&state.u[c]).t);
    }
    for j in 0..nj {
        let c = mesh.idx_raw(ir, j + ng, kr);
        probe.rhs_rho_u.push(state.rhs[c].rho_u);
        probe.rhs_rho_v.push(state.rhs[c].rho_v);
    }

    probe.face_y.clear();
    probe.face_tau.clear();
    probe.pred_rhs.clear();
    if probe.heavy {
        // The solver's own viscous flux, through the solver's own functions.
        // `assemble_viscous` builds exactly these `cells` (same mask: none, no
        // IBM here), reads the same `coord`, and calls `viscous_face_flux` with
        // the same `(axis, lo, hi, h)` for each face — so `tau` below is not a
        // reimplementation of the operator, it IS the operator, evaluated on the
        // state it just differenced.
        let cells = viscous_cell_states(&*mesh, &state.u, None, &gas, &visc);
        let coord = axis_centre_coords(&*mesh);
        let tau_at = |jr_lo: usize, jr_hi: usize| -> f64 {
            let c_lo = mesh.idx_raw(ir, jr_lo, kr);
            let c_hi = mesh.idx_raw(ir, jr_hi, kr);
            let h = coord[1][jr_hi] - coord[1][jr_lo];
            // `viscous_neighbour` is the identity without a solid mask, so the
            // two cell states go in unmodified, exactly as `assemble_viscous`
            // passes them.
            viscous_face_flux(1, &cells[c_lo], &cells[c_hi], h).stress[0]
        };
        for j in 0..nj {
            let jr = j + ng;
            let tau_m = tau_at(jr - 1, jr);
            let tau_p = tau_at(jr, jr + 1);
            probe.face_y.push(0.5 * (coord[1][jr - 1] + coord[1][jr]));
            probe.face_tau.push(tau_m);
            probe.pred_rhs.push((tau_p - tau_m) / mesh.spacing(1, j));
        }
        let jr = nj - 1 + ng;
        probe.face_y.push(0.5 * (coord[1][jr] + coord[1][jr + 1]));
        probe.face_tau.push(tau_at(jr, jr + 1));
    }
    probe.captures += 1;
}

// ── App construction ────────────────────────────────────────────────────────

/// The step `cfd_solver::cfl_system` would pick, replicated so every run uses
/// `fixed_dt` and is exactly reproducible.
///
/// The inviscid part is `cfd_solver::inviscid_lambda(vel, a, [dx, dy, dz])`
/// (public since the `cfl-consistency-land` work) and the viscous part is the
/// `2ν(1/dx² + 1/dy² + 1/dz²)` term `cfl_system` adds when `config.viscous`;
/// written out here rather than called so this file stays a pure consumer of
/// the solver's *results*. Nothing in the gates depends on the two agreeing —
/// `fixed_dt` is set, so `cfl_system` returns before computing anything — but a
/// reader can check the two expressions against each other by eye.
fn dt_cfl(ny: usize) -> f64 {
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();
    let (dx, dy, dz) = (1.0 / NX as f64, H / ny as f64, 1.0 / NZ as f64);
    let nu = MU / RHO0;
    let lambda = (U_WALL.abs() + a0) / dx
        + a0 / dy
        + a0 / dz
        + 2.0 * nu * (1.0 / (dx * dx) + 1.0 / (dy * dy) + 1.0 / (dz * dz));
    CFL / lambda
}

/// `start_from_exact = true` seeds the exact linear profile; otherwise the gas
/// is quiescent and the moving wall spins the profile up.
///
/// `viscous = false` builds the **same** case with `viscous_system` not
/// scheduled. Differencing the two RHS fields isolates the viscous operator
/// exactly, with nothing re-implemented.
fn build_app(ny: usize, dt: f64, start_from_exact: bool, viscous: bool) -> App {
    let gas = IdealGas::air();
    let p0 = RHO0 * gas.r_gas * T0;
    let init = move |x: Vec3| {
        let u = if start_from_exact { exact_u(x[1]) } else { 0.0 };
        gas.prim_to_cons(&PrimVar::new(RHO0, u, 0.0, 0.0, p0, T0))
    };

    let mesh = UniformMeshConfig {
        nx: NX,
        ny,
        nz: NZ,
        ng: NG,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, H, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // y-lo: stationary no-slip wall. y-hi: no-slip wall translating at +U in x.
    // x: BoundaryRegistry's default zero-gradient (the flow is x-invariant).
    // z: slip walls, so the z stencil contributes nothing.
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::YLo, MovingNoSlipWall::new(0.0, 0.0, 0.0))
        .with(BoundarySide::YHi, MovingNoSlipWall::new(U_WALL, 0.0, 0.0))
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: CFL,
            fixed_dt: Some(dt),
            viscous,
        }));
    app.add_resource(Viscosity::Constant(MU));
    app.add_resource(ColumnProbe::default());
    app.add_update_system(column_probe_system, MeshScheduleSet::PostFlux);
    app.prepare();
    app
}

// ── Reading the solver's own viscous momentum flux ──────────────────────────

/// `τ⁻_j`, `τ⁺_j` and the operator's own RHS assembly for the captured column —
/// all three **read out of the probe**, which obtained them from
/// `cfd_solver::viscous_face_flux`. Nothing in this file differences a velocity
/// field.
///
/// `cfd_solver::assemble_viscous` writes the x-momentum RHS of owned cell `j`,
/// for the `y` axis, as
///
/// ```text
///   RHS_j |_y = [ τ⁺_j − τ⁻_j ] / Δy_j ,
///   τ^∓_j     = viscous_face_flux(1, lo, hi, h).stress[0]
///             = μ_f · ( ∂u/∂y + ∂v/∂x )|_face ,
///   μ_f       = ½(μ_lo + μ_hi),   ∂u/∂y = (u_hi − u_lo)/h ,
/// ```
///
/// a **conservative face-flux difference** with face-averaged `μ` and the full
/// symmetric stress tensor (the `−⅔ μ ∇·u` term lands on the *normal*
/// component, `stress[1]` here, so it does not enter `τ_xy`). The `∂v/∂x` term
/// comes from the two cells' centred gradients; in this case `v ≡ 0` and the
/// flow is `x`-invariant, so it contributes nothing, which is *why* a scalar
/// `τ_xy` is the whole story here — and equally why this gate says nothing
/// about the cross-derivative machinery (README Sec. 5, weakness 2).
///
/// `τ⁻_0` is therefore the momentum flux the shipped operator applies at the
/// lower wall, with `u_{−1}` taken from the solver's own BC-filled ghost layer,
/// and `τ⁺_{nj−1}` the same at the upper wall. Gate **B5** checks `pred_rhs`
/// against the measured viscous RHS, which is what proves the probe called the
/// operator the way `assemble_viscous` calls it.
struct Stencil {
    /// `y` of the `nj + 1` y-faces of the column, lowest first.
    face_y: Vec<f64>,
    /// The solver's viscous momentum flux through each of them.
    face_tau: Vec<f64>,
    /// `[τ⁺_j − τ⁻_j]/Δy_j` per owned cell — the operator's own RHS assembly.
    pred_rhs: Vec<f64>,
}

/// Lift the probe's solver-computed numbers into [`Stencil`], refusing a probe
/// that was captured with `heavy` off (which would silently gate an empty read).
fn stencil(probe: &ColumnProbe) -> Stencil {
    assert_eq!(
        probe.face_tau.len(),
        probe.n_owned() + 1,
        "the probe captured no viscous face flux — `heavy` was not set on the \
         final substep, so there is nothing to gate",
    );
    Stencil {
        face_y: probe.face_y.clone(),
        face_tau: probe.face_tau.clone(),
        pred_rhs: probe.pred_rhs.clone(),
    }
}

// ── Measurement of the owned profile ────────────────────────────────────────

struct Measured {
    y: Vec<f64>,
    u: Vec<f64>,
    max_rel: f64,
    l2_rel: f64,
    all_positive: bool,
    monotone: bool,
    mach_max: f64,
    dt_max_k: f64,
    drho_rel_max: f64,
    v_over_u_max: f64,
}

fn measure(app: &App) -> Measured {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let gas = IdealGas::air();
    assert!(
        state.u.iter().all(|c| c.rho.is_finite() && c.rho > 0.0),
        "Couette state went non-physical",
    );

    let [ni, nj, nk] = mesh.dims();
    let (mut mach, mut dtk, mut drho, mut vmax) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let p = gas.cons_to_prim(&state.u[c]);
                let v = (p.u * p.u + p.v * p.v + p.w * p.w).sqrt();
                mach = mach.max(v / gas.sound_speed(&state.u[c]));
                dtk = dtk.max((p.t - T0).abs());
                drho = drho.max(((p.rho - RHO0) / RHO0).abs());
                vmax = vmax.max((p.v.abs() + p.w.abs()) / U_WALL);
            }
        }
    }

    let (im, km) = (NX / 2, NZ / 2);
    let mut y = Vec::with_capacity(nj);
    let mut u = Vec::with_capacity(nj);
    for j in 0..nj {
        let c = mesh.idx(im, j, km);
        y.push(mesh.cell_centroid(c)[1]);
        u.push(state.u[c].rho_u / state.u[c].rho);
    }
    let mut max_rel = 0.0f64;
    let mut sq = 0.0f64;
    for i in 0..nj {
        let e = (u[i] - exact_u(y[i])) / U_WALL;
        max_rel = max_rel.max(e.abs());
        sq += e * e;
    }
    let l2_rel = (sq / nj as f64).sqrt();
    let all_positive = u.iter().all(|&v| v > 0.0);
    let monotone = (1..nj).all(|i| u[i] > u[i - 1]);

    Measured {
        y,
        u,
        max_rel,
        l2_rel,
        all_positive,
        monotone,
        mach_max: mach,
        dt_max_k: dtk,
        drho_rel_max: drho,
        v_over_u_max: vmax,
    }
}

/// The measured-profile block, shared by both modes.
fn measured_json(m: &Measured) -> String {
    format!(
        "  \"max_rel_vel_err\": {:.17e},\n  \"l2_rel_vel_err\": {:.17e},\n  \
         \"all_u_positive\": {},\n  \"u_monotone_increasing\": {},\n  \
         \"mach_max\": {:.6e},\n  \"dT_max_K\": {:.6e},\n  \
         \"drho_rel_max\": {:.6e},\n  \"v_over_U_max\": {:.6e},\n  \
         \"y\": {},\n  \"u\": {},\n  \"u_exact\": {}",
        m.max_rel,
        m.l2_rel,
        m.all_positive,
        m.monotone,
        m.mach_max,
        m.dt_max_k,
        m.drho_rel_max,
        m.v_over_u_max,
        jarr(&m.y),
        jarr(&m.u),
        jarr(&m.y.iter().map(|&y| exact_u(y)).collect::<Vec<_>>()),
    )
}

/// The wall-shear block: the solver's own viscous flux at both walls and every
/// interior face, plus the two negative controls.
fn shear_json(s: &Stencil) -> String {
    let tau_lo = s.face_tau[0];
    let tau_hi = s.face_tau[s.face_tau.len() - 1];
    let max_dev = s
        .face_tau
        .iter()
        .map(|t| ((t - TAU_EXACT) / TAU_EXACT).abs())
        .fold(0.0f64, f64::max);
    format!(
        "  \"tau_exact_Pa\": {TAU_EXACT:.17e},\n  \"tau_wall_lo_Pa\": {tau_lo:.17e},\n  \
         \"tau_wall_hi_Pa\": {tau_hi:.17e},\n  \"tau_lo_rel_err\": {lo:.17e},\n  \
         \"tau_hi_rel_err\": {hi:.17e},\n  \"tau_max_rel_dev_all_faces\": {max_dev:.17e},\n  \
         \"tau_lo_sign_positive\": {slo},\n  \"tau_hi_sign_positive\": {shi},\n  \
         \"control_tau_vs_1p5mu_rel_err\": {c1:.17e},\n  \
         \"control_tau_vs_sign_flipped_rel_err\": {c2:.17e},\n  \
         \"face_y\": {fy},\n  \"face_tau_Pa\": {ft}",
        lo = (tau_lo - TAU_EXACT) / TAU_EXACT,
        hi = (tau_hi - TAU_EXACT) / TAU_EXACT,
        slo = tau_lo > 0.0,
        shi = tau_hi > 0.0,
        // Negative control 1: the band must reject a 1.5x-wrong viscosity.
        c1 = ((tau_lo - 1.5 * TAU_EXACT) / (1.5 * TAU_EXACT)).abs(),
        // Negative control 2: the band must reject a sign-flipped viscous flux.
        c2 = ((tau_lo + TAU_EXACT) / TAU_EXACT).abs(),
        fy = jarr(&s.face_y),
        ft = jarr(&s.face_tau),
    )
}

/// Flip [`ColumnProbe::heavy`] on a prepared `App`.
///
/// `grass_app` exposes no typed `get_resource_mut`, so this goes through the raw
/// resource cell. Used to keep the extra full-mesh gradient pass out of the
/// `relax` ladder's millions of substeps and pay for it exactly once, on the
/// final substep whose numbers are reported.
fn set_probe_heavy(app: &mut App, heavy: bool) {
    let cell = app
        .resource_cell(std::any::TypeId::of::<ColumnProbe>())
        .expect("ColumnProbe not registered");
    cell.borrow_mut()
        .downcast_mut::<ColumnProbe>()
        .expect("ColumnProbe cell holds the wrong type")
        .heavy = heavy;
}

fn probe_of(app: &App) -> ColumnProbe {
    let p = app.get_resource_ref::<ColumnProbe>().unwrap();
    assert!(
        p.captures > 0,
        "ColumnProbe never ran — the PostFlux phase is not being scheduled",
    );
    p.clone()
}

fn main() {
    let t_start = std::time::Instant::now();
    let mode = arg_str("mode").unwrap_or_else(|| "relax".into());
    let ny = arg_usize("ny", 64);
    let max_seconds = arg_f64("max-seconds", 1800.0);
    let deadline = t_start + std::time::Duration::from_secs_f64(max_seconds);
    let mut stop_reason = "complete";
    let out = arg_str("out").unwrap_or_else(|| {
        format!("examples/bench_viscous_analytic/out/json/couette_{mode}_ny{ny}.json")
    });
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();

    // Gate B7: the moving wall must be a strict generalisation of the shipped
    // stationary no-slip wall, or a pass here says nothing about shipped code.
    let noslip_delta = assert_reduces_to_noslip(&gas);

    let dt = dt_cfl(ny);
    let head = format!(
        "  \"case\": \"couette_planar\",\n  \"mode\": {mode:?},\n  {prov},\n  \
         \"reference\": \"Brennen, An Internet Book on Fluid Dynamics, \
         'Couette and Planar Poiseuille Flow', Eq. (Bib7): u_x = U y / h, \
         tau = mu U / h; sign convention Oxford B5.3 Viscous Flow §1.10.2\",\n  \
         \"constants\": {{\n    \"H_m\": {H:.17e}, \"rho0_kg_m3\": {RHO0:.17e}, \
         \"T0_K\": {T0:.17e}, \"mu_Pa_s\": {MU:.17e}, \"nu_m2_s\": {nu:.17e}, \
         \"U_wall_m_s\": {U_WALL:.17e}, \"a0_m_s\": {a0:.17e}, \
         \"mach_wall\": {mw:.17e}, \"Re_H\": {re:.17e}, \"cfl\": {CFL:.17e},\n    \
         \"tau_exact_Pa\": {TAU_EXACT:.17e}, \"tau_relax_s\": {tr:.17e}\n  }},\n  \
         \"ny\": {ny},\n  \"nx\": {NX},\n  \"nz\": {NZ},\n  \"ng\": {NG},\n  \
         \"dy_m\": {dy:.17e},\n  \"dt_s\": {dt:.17e},\n  \
         \"re_cell\": {rec:.6e},\n  \"movingwall_vs_shipped_noslip_rel\": {noslip_delta:.6e}",
        prov = provenance(),
        nu = MU / RHO0,
        mw = U_WALL / a0,
        re = RHO0 * U_WALL * H / MU,
        tr = tau_relax(),
        dy = H / ny as f64,
        rec = RHO0 * U_WALL * (H / ny as f64) / MU,
    );

    match mode.as_str() {
        // ── Exact-profile IC, one substep: the pure-discretisation read ─────
        //
        // Nothing is integrated in time. Two bit-identical cases are built, one
        // with the viscous terms scheduled and one without, and run for exactly
        // one substep each; the difference of their x-momentum RHS *is*
        // `viscous_system`'s output.
        "exact" => {
            let mut app_v = build_app(ny, dt, true, true);
            set_probe_heavy(&mut app_v, true);
            app_v.run();
            let probe_v = probe_of(&app_v);
            assert_eq!(
                probe_v.captures, 1,
                "exact mode must take exactly one substep"
            );

            let mut app_i = build_app(ny, dt, true, false);
            app_i.run();
            let probe_i = probe_of(&app_i);

            // The two runs must have seen the same state, or the difference
            // below is not the viscous operator.
            let state_delta = probe_v
                .u_raw
                .iter()
                .zip(probe_i.u_raw.iter())
                .map(|(a, b)| (a - b).abs() / U_WALL)
                .fold(0.0f64, f64::max);
            assert!(
                state_delta < 1e-15,
                "viscous and inviscid twins saw different states ({state_delta:.3e} relative) \
                 — the RHS difference would not isolate viscous_system",
            );

            let s = stencil(&probe_v);
            let scale = MU * U_WALL / (H * H); // μU/H²: the RHS a curved profile of this amplitude carries

            // Gate B5: the face-flux form equals the solver's own viscous RHS.
            let mut id_resid = 0.0f64;
            // Gate B6: the operator annihilates the exact linear profile.
            let mut rhs_visc_max = 0.0f64;
            let mut rhs_visc = Vec::with_capacity(probe_v.n_owned());
            for j in 0..probe_v.n_owned() {
                let rv = probe_v.rhs_rho_u[j] - probe_i.rhs_rho_u[j];
                rhs_visc.push(rv);
                rhs_visc_max = rhs_visc_max.max(rv.abs() / scale);
                id_resid = id_resid.max((s.pred_rhs[j] - rv).abs() / scale);
            }
            let rhs_total_max = probe_v
                .rhs_rho_u
                .iter()
                .map(|r| r.abs() / scale)
                .fold(0.0f64, f64::max);
            let rhs_v_max = probe_v
                .rhs_rho_v
                .iter()
                .map(|r| r.abs() / scale)
                .fold(0.0f64, f64::max);

            let m = measure(&app_v);
            let body = format!(
                "{head},\n  \"rhs_scale_mu_U_over_H2\": {scale:.17e},\n  \
                 \"stencil_identity_resid\": {id_resid:.17e},\n  \
                 \"max_abs_rhs_visc_over_scale\": {rhs_visc_max:.17e},\n  \
                 \"max_abs_rhs_total_over_scale\": {rhs_total_max:.17e},\n  \
                 \"max_abs_rhs_rho_v_over_scale\": {rhs_v_max:.17e},\n  \
                 \"twin_state_delta\": {state_delta:.6e},\n  \
                 \"rhs_visc_rho_u\": {rvj},\n  \"pred_rhs_rho_u\": {prj},\n\
{shear},\n{meas},\n  \"stop_reason\": {sr:?},\n  \"max_seconds\": {max_seconds:.1},\n  \
                 \"wall_seconds\": {ws:.3}",
                rvj = jarr(&rhs_visc),
                prj = jarr(&s.pred_rhs),
                shear = shear_json(&s),
                meas = measured_json(&m),
                sr = stop_reason,
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        // ── Relax from rest to steady state ─────────────────────────────────
        "relax" => {
            let tau_mult = arg_f64("tau-mult", 25.0);
            let t_final = tau_mult * tau_relax();
            let nsteps = (t_final / dt).ceil() as usize;
            let mut app = build_app(ny, dt, false, true);
            let mut guard = 0usize;
            while app.get_resource_ref::<SolverState>().unwrap().step < nsteps as u64 {
                if std::time::Instant::now() >= deadline {
                    stop_reason = "wall_clock_cap";
                    break;
                }
                app.run();
                guard += 1;
                assert!(guard < 10 * nsteps + 10_000, "solver not completing steps");
            }
            // One final substep with the heavy read switched on: the viscous
            // face flux comes from the solver's own functions (see
            // `ColumnProbe`), which costs a full-mesh gradient pass and must not
            // be paid on every one of the millions of substeps above. The state
            // is at steady state by now, and `probe_vs_final_state_delta` below
            // records how far the probed stage state is from the reported field.
            set_probe_heavy(&mut app, true);
            app.run();

            let s0 = app.get_resource_ref::<SolverState>().unwrap();
            let (t_now, step) = (s0.time, s0.step);
            drop(s0);

            let probe = probe_of(&app);
            let s = stencil(&probe);
            let m = measure(&app);
            let scale = MU * U_WALL / (H * H);
            let rhs_total_max = probe
                .rhs_rho_u
                .iter()
                .map(|r| r.abs() / scale)
                .fold(0.0f64, f64::max);

            // The probe holds the input state of the *last* RK substep, not the
            // final state. Report how far apart they are so the wall-shear read
            // is not silently taken from a stage state.
            let mut stage_delta = 0.0f64;
            for j in 0..m.u.len() {
                stage_delta = stage_delta.max((probe.u_raw[probe.jr(j)] - m.u[j]).abs() / U_WALL);
            }

            // Bound on the remaining start-up transient: the n = 1 Fourier mode
            // of Couette start-up has amplitude 2U/π.
            let residual = (2.0 / std::f64::consts::PI) * (-t_now / tau_relax()).exp();
            let body = format!(
                "{head},\n  \"tau_mult\": {tau_mult:.17e},\n  \
                 \"t_final_s\": {t_now:.17e},\n  \"steps\": {step},\n  \
                 \"transient_residual_bound\": {residual:.6e},\n  \
                 \"max_abs_rhs_total_over_scale\": {rhs_total_max:.17e},\n  \
                 \"probe_vs_final_state_delta\": {stage_delta:.6e},\n  \
                 \"rhs_scale_mu_U_over_H2\": {scale:.17e},\n\
{shear},\n{meas},\n  \"stop_reason\": {sr:?},\n  \"max_seconds\": {max_seconds:.1},\n  \
                 \"wall_seconds\": {ws:.3}",
                shear = shear_json(&s),
                meas = measured_json(&m),
                sr = stop_reason,
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        other => panic!("unknown --mode {other:?}; want exact | relax"),
    }
}
