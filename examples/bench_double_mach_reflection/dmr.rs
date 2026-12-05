//! The double Mach reflection problem itself: states, initial condition, the
//! position/time-dependent boundary conditions, and the discrete mass budget.
//!
//! Setup is Woodward & Colella (1984), §IVc, p. 136, verbatim:
//!
//! > Our test problem involves a Mach 10 shock in air (γ = 1.4) which initially
//! > makes a 60° angle with a reflecting wall. The undisturbed air ahead of the
//! > shock has a density of 1.4 and a pressure of 1. The reflecting wall lies
//! > along the bottom of the problem domain, beginning at x = 1/6. The shock
//! > makes a 60° angle with the x axis and extends to the top of the problem
//! > domain at y = 1. The short region from x = 0 to x = 1/6 along the bottom
//! > boundary at y = 0 is always assigned values for the initial post-shock
//! > flow. […] The left-hand boundary is also assigned values for the initial
//! > post-shock flow, and at the right-hand boundary, at x = 4, all gradients
//! > are set to zero. The values along the top boundary are set to describe the
//! > exact motion of the initial Mach 10 shock.
//!
//! The reported time is t = 0.2.
//!
//! The owner-only `cfd_boundary::BoundaryCondition` trait (`ghost(interior,
//! side, eos)`) cannot express any of the three interesting boundaries here —
//! the bottom switches rule at x = 1/6, and the top is a function of position
//! *and* time. So this benchmark registers its own `Boundary`-phase system,
//! which reads the face centroid and the solver clock. It is generic over
//! `FvMesh`, so the identical boundary treatment runs on the uniform grid and
//! on the p4est forest.

use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::RiemannFlux;
use cfd_solver::{RiemannFluxResource, RkStage, SolverState};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{BoundarySide, FieldRegistry, FvMesh, Vec3};
use grass_scheduler::{Res, ResMut};

/// Ratio of specific heats.
pub const GAMMA: f64 = 1.4;
/// Gas constant. The problem is dimensionless; R only scales the (unused)
/// temperature, so 1 keeps `PrimVar::t` meaningful as p/ρ.
pub const R_GAS: f64 = 1.0;
/// Where the reflecting wall starts on the bottom boundary.
pub const X_WALL_START: f64 = 1.0 / 6.0;
/// Incident shock Mach number.
pub const MACH: f64 = 10.0;
/// Final (reported) time.
pub const T_FINAL: f64 = 0.2;

/// Undisturbed state ahead of the shock: ρ = 1.4, u = v = 0, p = 1.
pub fn pre_shock(eos: &IdealGas) -> ConsVar {
    eos.prim_to_cons(&PrimVar::new(1.4, 0.0, 0.0, 0.0, 1.0, 1.0 / (1.4 * R_GAS)))
}

/// Post-shock state behind the Mach 10 shock, rotated into the grid frame.
///
/// The normal-shock relations at M = 10, γ = 1.4 ahead of (ρ, p) = (1.4, 1)
/// give ρ = 8, p = 116.5 and a post-shock speed of 8.25 along the shock normal;
/// the shock normal makes 30° with the x axis, hence
/// (u, v) = 8.25·(cos 30°, −sin 30°).
pub fn post_shock(eos: &IdealGas) -> ConsVar {
    let speed = 8.25;
    let u = speed * (std::f64::consts::FRAC_PI_6).cos();
    let v = -speed * (std::f64::consts::FRAC_PI_6).sin();
    eos.prim_to_cons(&PrimVar::new(8.0, u, v, 0.0, 116.5, 116.5 / (8.0 * R_GAS)))
}

/// x of the undisturbed incident shock at height `y` and time `t`.
///
/// The shock line makes 60° with the x axis and passes through (1/6, 0) at
/// t = 0; it travels along its own normal at speed `MACH · a_pre` with
/// a_pre = sqrt(γ p/ρ) = 1, so its trace moves in x at MACH/sin 60° = 20/√3.
/// At y = 1 this is the familiar x_s(t) = 1/6 + (1 + 20 t)/√3.
pub fn shock_x(y: f64, t: f64) -> f64 {
    const INV_SQRT3: f64 = 0.577_350_269_189_625_7; // 1/√3
    X_WALL_START + y * INV_SQRT3 + MACH * 2.0 * INV_SQRT3 * t
}

/// Initial condition: post-shock left of the shock line, undisturbed right of
/// it, decided at the cell centre. Woodward & Colella initialise "with a pure
/// shock jump which was given the narrowest possible description on the grid";
/// they note the resulting starting error explicitly (p. 136) and Kemm (2014)
/// shows that smearing it does not help, so the sharp cell-centre jump is kept.
pub fn initial_state(eos: &IdealGas, x: Vec3) -> ConsVar {
    if x[0] < shock_x(x[1], 0.0) {
        post_shock(eos)
    } else {
        pre_shock(eos)
    }
}

/// Shu–Osher TVD-RK3 stage times relative to the step start: the stages
/// evaluate the operator at t, t+dt and t+dt/2. The top boundary is explicitly
/// time dependent, so the stage offset is applied rather than freezing the BC
/// at the step time.
fn stage_time(ss: &SolverState) -> f64 {
    match ss.rk_stage {
        RkStage::First => ss.time,
        RkStage::Second => ss.time + ss.dt,
        RkStage::Third => ss.time + 0.5 * ss.dt,
    }
}

/// `Boundary`: fill every physical-boundary ghost for the DMR configuration.
pub fn dmr_boundary_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    ss: Res<SolverState>,
) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let _ = &*eos; // the registered EOS is the same ideal gas; kept for ordering
    let pre = pre_shock(&gas);
    let post = post_shock(&gas);
    let t = stage_time(&ss);
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");

    mesh.for_each_face(&mut |f| {
        let Some(p) = f.patch else { return };
        let side = BoundarySide::from_index(p).expect("valid boundary side");
        let interior = state.u[f.owner];
        let ghost_centre = mesh.cell_centroid(f.other);
        state.u[f.other] = match side {
            // Inflow: the initial post-shock flow, as prescribed.
            BoundarySide::XLo => post,
            // x = 4: zero gradient.
            BoundarySide::XHi => interior,
            BoundarySide::YLo => {
                if f.centroid[0] < X_WALL_START {
                    // Ahead of the wall foot: hold the post-shock inflow, which
                    // is what keeps the reflected shock attached to the wall.
                    post
                } else {
                    // Inviscid reflecting wall.
                    let mut g = interior;
                    g.rho_v = -g.rho_v;
                    g
                }
            }
            // Top: the exact position of the undisturbed Mach 10 shock, sampled
            // at the ghost cell centre so the jump sits where the analytic shock
            // line actually is for this ghost row.
            BoundarySide::YHi => {
                if ghost_centre[0] < shock_x(ghost_centre[1], t) {
                    post
                } else {
                    pre
                }
            }
            // The z faces bound a single-cell-thick slab: slip walls keep the
            // problem exactly two-dimensional (w ≡ 0 ⇒ the z flux never touches
            // ρ, ρu, ρv or ρE).
            BoundarySide::ZLo | BoundarySide::ZHi => {
                let mut g = interior;
                g.rho_w = -g.rho_w;
                g
            }
        };
    });
}

/// Running account of the mass that the discrete scheme pushed out through the
/// *physical* boundaries, in exactly the arithmetic the integrator uses.
///
/// Why this exists: the DMR domain has an inflow and an outflow, so total mass
/// is not constant and "mass is conserved" cannot be checked by comparing
/// M(0.2) with M(0). What *is* checkable to round-off is the budget. Summing
/// the flux divergence over owned cells makes every interior face cancel
/// identically — including the coarse/fine faces across an AMR refinement jump,
/// which is the whole point — leaving only boundary faces. Shu–Osher RK3
/// composes to
///
/// ```text
/// U^{n+1} = U^n + dt [ 1/6 L(U^n) + 1/6 L(U^(1)) + 2/3 L(U^(2)) ],
/// ```
///
/// so the exact discrete mass change over a step is `dt` times that weighting
/// of the per-stage boundary mass flux. Any mismatch between the measured
/// M(0.2) − M(0) and this accumulated budget is a conservation error in the
/// interior face treatment.
#[derive(Default)]
pub struct MassBudget {
    /// Σ over steps of dt · Σ_stages w_s · (net boundary mass outflow)_s.
    pub outflow: f64,
}

const RK3_WEIGHTS: [f64; 3] = [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0];

/// `PostFlux`: accumulate the weighted boundary mass flux for this stage.
///
/// Must run after the boundary ghosts are filled and with the same left/right
/// states the flux system used. `muscl_flux_system` deliberately leaves
/// physical-boundary faces first order (owner cell value against the BC ghost),
/// which is what this reproduces.
pub fn mass_budget_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    ss: Res<SolverState>,
    mut budget: ResMut<MassBudget>,
) {
    let state = reg.expect::<CfdState>("CfdState not registered");
    let eos_ref: &dyn Eos = &*eos.0;
    let flux_ref: &dyn RiemannFlux = &*flux.0;
    let w = RK3_WEIGHTS[match ss.rk_stage {
        RkStage::First => 0,
        RkStage::Second => 1,
        RkStage::Third => 2,
    }];
    let mut out = 0.0;
    mesh.for_each_face(&mut |f| {
        if f.patch.is_none() {
            return;
        }
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let fl = flux_ref.flux_normal(&state.u[f.owner], &state.u[f.other], eos_ref, nhat);
        out += fl.rho * area;
    });
    budget.outflow += ss.dt * w * out;
}
