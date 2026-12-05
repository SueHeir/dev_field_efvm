//! `bench_viscous_conservation` — **discrete conservation of the viscous
//! (Navier–Stokes) path** in a closed, no-slip, adiabatic box: total mass, total
//! momentum and total energy drift over >= 1000 steps, against a band derived
//! from round-off scaling and committed before the first production run.
//!
//! # Why this benchmark exists, and why it is only now meaningful
//!
//! Every conservation gate this repository had before it is **inviscid Euler**:
//! `periodic_advected_pulse` (mass only, `viscous = false`), the global-mass
//! check inside `p4est_multirank` (slip-wall Euler box), and
//! `crates/test_cfd/tests/p4est_euler.rs`. The entire entry-heating ladder —
//! plume–surface interaction, re-entry, coupled material response — is
//! **viscous**, and nothing measured whether the viscous RHS conserves what it
//! must.
//!
//! Before 2026-12 there was nothing to gate: `viscous_system` added, per cell,
//! `(0, mu grad^2 u, ..., u . (mu grad^2 u) + kappa grad^2 T)`, which carries
//! only `u . (div tau)` of the correct `div(tau . u) = u . (div tau) + tau : grad u`.
//! The shear-work term `tau : grad u` — every watt of viscous heating — was
//! simply absent, so total energy *could not* be conserved and a conservation
//! gate would only have re-measured that known hole. The predecessor run of this
//! benchmark (branch `auto/cfd-efvm-viscous-conservation-box`, commit `977d6a1`)
//! did exactly that and recorded the FAIL: the energy drift sat 4–6 orders above
//! the band and equalled the missing dissipation to five significant figures.
//!
//! `cfd_solver::assemble_viscous` is now a **conservative face-flux difference**:
//! one `ViscousFaceFlux` value per face, read with opposite sign by the two cells
//! that share it, carrying the full Newtonian stress `tau` (Stokes' hypothesis,
//! dilatation included), the shear work `sum_i tau_i,d u_i`, and the Fourier heat
//! flux `q_d = -k dT/dx_d`. So `sum_c V_c RHS_c` telescopes to the domain-boundary
//! flux, and for a **stationary adiabatic wall that boundary flux is identically
//! zero**. Total energy in a closed box is therefore an *exact* discrete
//! invariant, not an approximate one — which is what makes a round-off band the
//! right band, and what makes this a test the code can fail.
//!
//! # The two cases
//!
//! * **`box`** — closed box, `[0,L]^2` with `L = 1 m`, **no-slip adiabatic walls**
//!   on x and y, slip (symmetry) on the single-cell z axis, `Viscosity::Constant`.
//!   Initial condition is the divergence-free cellular vortex
//!   `u =  U sin^2(pi x/L) sin(2 pi y/L)`, `v = -U sin(2 pi x/L) sin^2(pi y/L)`,
//!   which vanishes identically on all four walls, so no-slip is satisfied
//!   exactly at `t = 0` and there is no impulsive-start singularity to confound
//!   the measurement. Uniform `rho`, uniform `p`, so `mu` is uniform too.
//!
//! * **`sutherland`** — the same closed adiabatic box, but with the **shipped
//!   default transport model**, `Viscosity::Sutherland`, *across a temperature
//!   gradient*: `T(x) = T_m + T_a cos(pi x/L)`, uniform `p`, `rho = p/(R T)`.
//!   `cos(pi x/L)` has zero normal derivative on both x walls, so the adiabatic
//!   wall is consistent with the initial condition and the interior.
//!
//!   This is the case the predecessor's follow-up named, and it tests something
//!   the `box` case cannot. With `mu` uniform, the face value `mu_f` and the cell
//!   value `mu(T_c)` coincide and a cell-centred `mu(T_c) grad^2 u` operator is
//!   indistinguishable from the face-flux `div(mu grad u)`. With `mu` varying
//!   they are different operators, and only the face-flux one conserves: a
//!   cell-centred one evaluates a *different* `mu` for the two cells sharing a
//!   face, so the face's two contributions no longer cancel. Here `mu` varies by
//!   a factor 2.5553 across the box, so that distinction is live, and the energy
//!   invariant still has to hold to round-off. **No gate in this repository
//!   exercises `Viscosity::Sutherland` with a non-uniform `T` at all.**
//!
//! The doubly periodic decaying shear layer the predecessor also ran is
//! deliberately **not** here: it is a follow-on, because
//! `StructuredBoundaryPlugin`'s periodic wrap refuses a decomposed mesh, so that
//! case cannot run under MPI until FIELD grows a periodic rank-wrap halo.
//!
//! # Why a conservation statement is possible at all here
//!
//! Three properties of the discretisation are load-bearing. They are checked by
//! the controls rather than assumed:
//!
//! 1. The inviscid sweep (`cfd_solver::flux_system`) is a **two-sided scatter**
//!    of one face flux, so on a uniform mesh an interior face's contributions to
//!    its two cells cancel in floating point exactly.
//! 2. At a `NoSlipWall` face the reflected ghost copies `rho` and `rho_e` and
//!    negates all three momenta. So (a) the HLLC star state has `u* = 0` and the
//!    inviscid mass and energy fluxes are identically zero; (b) the face velocity
//!    `0.5 (u_ghost + u_cell)` is identically zero in all three components, so
//!    the viscous shear-work flux `sum_i tau_i,n * 0.5 (u_lo + u_hi)_i` is
//!    identically zero whatever `tau` is; and (c) copying `rho` and `rho_e`
//!    leaves `|rho u|^2`, hence the kinetic energy, hence `p` and `T`, unchanged,
//!    so `T_ghost = T_cell` and the Fourier flux `-k (T_hi - T_lo)/h` is
//!    identically zero. The wall is **adiabatic and does no work, exactly**.
//! 3. On the z axis `w == 0` and the slip ghost copies `u` and `v`, so the z-face
//!    velocity has zero normal component; the z-face shear-work flux is therefore
//!    zero as well, and the two z faces of the single z cell carry bit-identical
//!    stress (both take their tangential gradient one-sided from the same fluid
//!    cell), so their difference vanishes.
//!
//! **Momentum is not an invariant of a walled box** — the walls exert a reaction
//! force, which is exactly what a non-zero wall momentum flux is. It is measured
//! and reported for both cases, in the tables and in the JSON, and it is **not
//! gated**. Gating it would be gating a quantity the continuum problem does not
//! conserve either. The cellular vortex happens to be symmetric enough that the
//! net reaction nearly cancels, but that is a symmetry of this one initial
//! condition, not a conservation law, and this benchmark does not dress it up as
//! one. A momentum budget closed against the *integrated wall impulse* is a
//! separate piece of machinery and a stated follow-up.
//!
//! # The band, and why it is a round-off band
//!
//! Fixed **before** the first production run, from round-off scaling alone, with
//! no reference to any measured value (this is unchanged from the predecessor
//! commit `8f70f41`, where it was committed before that run too):
//!
//! ```text
//!     tol(N_cells, n_steps) = K * eps * (stages * n_steps) * sqrt(N_cells)
//!     K = 20,  eps = f64::EPSILON = 2.220446049250313e-16,  stages = 3 (TVD-RK3)
//! ```
//!
//! Reasoning: each cell's conserved state accrues an `O(eps * |u_c|)` rounding
//! per RK substage from the `u += dt * rhs` update. Those errors are
//! sign-independent across cells, so their contribution to a *global sum* of
//! `N_cells` terms grows as `sqrt(N_cells)` (a random walk in space), and the
//! substage count `stages * n_steps` enters linearly (a worst-case, correlated
//! walk in time — deliberately pessimistic relative to the `sqrt` a random time
//! walk would give). `K = 20` is the safety factor covering the per-face
//! arithmetic and the summation order of the reduction itself.
//!
//! The **discriminating prediction** of this band is what makes it a test and not
//! a fudge factor: round-off drift scales with step count and is **independent of
//! `mu`**, whereas a non-conservative viscous flux scales **with `mu`** and does
//! **not** shrink under mesh refinement. So the matrix sweeps `mu` at fixed `dt`
//! and fixed step count, and separately sweeps resolution at fixed `dt` and fixed
//! step count (i.e. at a fixed physical end time), and the band has to hold in
//! every column.
//!
//! # The power guard — why a PASS here is not vacuous
//!
//! A conservation test passes trivially if nothing happens. So a second
//! pre-registered threshold is required of every *viscous* case, alongside the
//! band:
//!
//! ```text
//!     power = |d_KE_visc / E0| / tol   must be >= SNR_MIN = 1e3
//!     d_KE_visc = d_KE(this run) - d_KE(the same run with viscous = false)
//! ```
//!
//! **The subtraction is load-bearing, and the first run of this benchmark got it
//! wrong.** The raw kinetic-energy change `d_KE` is *not* the viscous
//! dissipation: a closed box at `M ~ 0.1` exchanges kinetic and internal energy
//! reversibly through pressure work as the vortex drives acoustic motion, and
//! that exchange is present with the viscous terms switched off. Measured, at
//! `N = 64` over 2000 steps, the inviscid control moves `d_KE/E0 = -1.548e-5`
//! while `mu0/10` moves `-2.467e-5` — so a raw-`d_KE` guard would have credited
//! the `mu0/10` case with 1.4e4 bands of "viscous" signal when only 1/3 of it was
//! viscous at all, and would have scored the *inviscid control itself* at 9.1e3.
//! That is a guard that cannot fail, i.e. not a guard.
//!
//! So every dissipating case runs its own **inviscid twin** in-process: the
//! identical case, resolution, `dt`, step count and initial condition with
//! `viscous = false`, whose `d_KE` is subtracted. What remains is the kinetic
//! energy the viscous operator removed over and above what the same
//! configuration would have exchanged anyway. Clearing the guard then means: the
//! viscous terms moved at least `SNR_MIN` bands' worth of energy out of kinetic,
//! and total energy still did not move by one band.
//!
//! The subtraction is a difference of two separate trajectories, so it is exact
//! only to the extent that the two runs' *acoustic* behaviour matches; the
//! viscous run damps the acoustics slightly, so `d_KE_visc` carries an
//! `O(viscous effect)` error on an `O(viscous effect)` quantity. It is therefore
//! an estimate, not an identity — but it scales with `mu` the way the real
//! dissipation must (measured `1 : 9.56 : 66.0` across `mu0/10 : mu0 : 10 mu0`,
//! linear at small `mu` and saturating once the vortex decays inside the run),
//! whereas raw `d_KE` scaled `1 : 4.2 : 25`.
//!
//! A case that satisfies the band but not the power guard is reported
//! **INCONCLUSIVE**, never PASS: it has not demonstrated that the test had the
//! resolution to see a defect. This is what rules out "it passed because `mu` was
//! too small to matter" — the very trap that makes air's physical `mu` unusable
//! at `L = 1 m` (the `sut_macro` diagnostic in the matrix exists to show that
//! failing, on purpose).
//!
//! `Phi`, the independent leading-order shear-dissipation integral the
//! predecessor used to *diagnose* the old defect, is still computed for
//! constant-`mu` cases and still reported — but it is now only a magnitude
//! cross-check, and it is explicitly **not** gated. It was derived for the old
//! `mu grad^2 u` operator and omits the tangential and dilatational parts of the
//! real `tau : grad u`, so `-dE/int(Phi dt)` is no longer expected to be 1; what
//! is expected, and is gated, is `dE ~ 0`.
//!
//! # Running
//!
//! ```sh
//! cargo run --release --bin bench_viscous_conservation -- --case quick
//! python3 examples/bench_viscous_conservation/sweep.py --plan
//! python3 examples/bench_viscous_conservation/sweep.py --build
//! python3 examples/bench_viscous_conservation/sweep.py --run
//! python3 examples/bench_viscous_conservation/sweep.py --plot
//! ```

use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, NoSlipWall, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{sutherland_viscosity, Eos, IdealGas, Viscosity};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;

// ── Case constants (declarative; identical for every case in the matrix) ─────

/// Domain edge length [m] for the constant-`mu` `box` case.
const L_BOX: f64 = 1.0;
/// Domain edge length [m] for the `sutherland` case: 50 um.
///
/// Air's physical `mu ~ 1.8e-5 Pa.s` is ~2e4 times smaller than the `mu0` the
/// `box` case pins, and `Viscosity::Sutherland` has no amplitude knob — it *is*
/// air. The viscous signal-to-band ratio derived in the module docs scales as
/// `mu U^2 / (L N^2 (a + U) E0)`, i.e. **inversely with `L`** and independently
/// of `dt` and of the step count, so the only way to lift air's own `mu(T)`
/// clear of the round-off floor is to shrink the box. At `L = 1 m` the drift and
/// the band are the same size and nothing can be concluded; the `sut_macro`
/// diagnostic in the matrix is exactly that run, kept in order to show it. See
/// the README's weakness 2 for the Knudsen-number consequence and why discrete
/// conservation is nonetheless a property of the *algebra*, not of the physics.
const L_SUT: f64 = 5.0e-5;

/// Reference density [kg/m^3] — the uniform initial density of the `box` case.
const RHO0: f64 = 1.225;
/// Reference pressure [Pa] — uniform in both cases.
const P0: f64 = 101325.0;
/// Velocity scale [m/s]. In the `box` case `M = U_REF / a0 = 34 / 340.3 = 0.0999`,
/// i.e. the nearly-incompressible regime, so the flow is a smooth vortical field
/// with no shocks and the conservation statement is not contaminated by limiter
/// switching. In the `sutherland` case the coldest sound speed is `a(200 K) =
/// 283.4 m/s`, so `M <= 0.12`.
const U_REF: f64 = 34.0;

/// `sutherland` case mean temperature [K].
const T_MEAN: f64 = 450.0;
/// `sutherland` case temperature half-amplitude [K]: `T` spans 200 K .. 700 K,
/// over which air's Sutherland `mu` spans 1.3365e-5 .. 3.4150e-5 Pa.s, a factor
/// of **2.5553**. That factor is the whole point of the case: with `mu` uniform a
/// cell-centred `mu(T_c) grad^2 u` and the face-flux `div(mu grad u)` are the
/// same operator, and with `mu` varying they are not.
///
/// The span is capped at 700 K rather than pushed wider on purpose. The explicit
/// stability limit is set by the *hottest* cell (`dt ~ h^2 / alpha`, and
/// `alpha = mu/(rho Pr)` rises steeply with `T` because `mu` rises and `rho`
/// falls), while the dissipation that the power guard needs is set by the
/// *mean* `mu`. Widening the span to 1200 K would therefore cut `dt` — and with
/// it the power — by a third while buying only a factor 1.39 more `mu`
/// variation. 200..700 K keeps the finest rung clear of the power guard; the
/// README records the arithmetic.
const T_AMP: f64 = 250.0;

/// The reference constant viscosity `mu0` [Pa.s] for the `box` case, set by
/// `Re = rho U L / mu = 100`. Deliberately ~2e4x air's physical `1.8e-5`:
/// `Viscosity::Constant` exists precisely so a case can pin a Reynolds number in
/// a compressible solver, and at air's real `mu` on a 1 m box the viscous terms
/// sit at the round-off floor and the benchmark measures nothing (which is what
/// `L_SUT` is for).
const MU0: f64 = RHO0 * U_REF * L_BOX / 100.0;

/// TVD-RK3 substages per completed step.
const STAGES: usize = 3;
/// Band safety factor (see module docs). Fixed before the first production run.
const BAND_K: f64 = 20.0;
/// Pre-registered minimum `|d_KE| / band` for a viscous case to be allowed to
/// read PASS rather than INCONCLUSIVE (see module docs, "the power guard").
const SNR_MIN: f64 = 1.0e3;

// ── Band ─────────────────────────────────────────────────────────────────────

/// Pre-registered round-off band for a *relative* invariant drift after
/// `n_steps` completed TVD-RK3 steps on `n_cells` owned cells.
fn band(n_cells: usize, n_steps: usize) -> f64 {
    BAND_K * f64::EPSILON * (STAGES * n_steps) as f64 * (n_cells as f64).sqrt()
}

// ── Case definition ──────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Case {
    /// Closed box, no-slip adiabatic walls, uniform `T`, constant `mu`.
    ClosedBox,
    /// Closed box, no-slip adiabatic walls, `T(x) = T_m + T_a cos(pi x/L)`.
    SutherlandBox,
}

impl Case {
    fn name(self) -> &'static str {
        match self {
            Case::ClosedBox => "box",
            Case::SutherlandBox => "sutherland",
        }
    }
    /// Domain edge length [m].
    fn edge(self) -> f64 {
        match self {
            Case::ClosedBox => L_BOX,
            Case::SutherlandBox => L_SUT,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Transport {
    /// `viscous = false`: the inviscid Euler path, untouched.
    Inviscid,
    /// `viscous = true` with a pinned constant `mu` (may be 0.0).
    Constant(f64),
    /// `viscous = true` with air's Sutherland `mu(T)` — the shipped default, and
    /// what every entry-heating case would use.
    Sutherland,
}

impl Transport {
    fn viscous(self) -> bool {
        !matches!(self, Transport::Inviscid)
    }
    fn label(self) -> String {
        match self {
            Transport::Inviscid => "inviscid".to_owned(),
            Transport::Constant(mu) => format!("mu={mu:.6e}"),
            Transport::Sutherland => "sutherland".to_owned(),
        }
    }
    /// `mu` for the independent dissipation integral. `None` when `mu` is not a
    /// single constant (Sutherland), in which case `Phi` is not computed.
    fn const_mu(self) -> Option<f64> {
        match self {
            Transport::Inviscid => Some(0.0),
            Transport::Constant(mu) => Some(mu),
            Transport::Sutherland => None,
        }
    }
    /// Whether the viscous terms can contribute anything at all. The two negative
    /// controls (`Inviscid`, `Constant(0.0)`) cannot, so the power guard does not
    /// apply to them: they exist to *measure* the round-off floor, not to clear it.
    fn can_dissipate(self) -> bool {
        match self {
            Transport::Inviscid => false,
            Transport::Constant(mu) => mu != 0.0,
            Transport::Sutherland => true,
        }
    }
}

// ── Initial conditions ───────────────────────────────────────────────────────

/// Divergence-free cellular vortex that vanishes on every wall of `[0,L]^2`:
/// `u = U sin^2(pi x/L) sin(2 pi y/L)`, `v = -U sin(2 pi x/L) sin^2(pi y/L)`.
/// `div u = (pi U/L)[sin(2pi x/L) sin(2pi y/L)] - (pi U/L)[sin(2pi x/L) sin(2pi y/L)] = 0`.
fn vortex_velocity(l: f64, x: f64, y: f64) -> (f64, f64) {
    let (sx, sy) = (std::f64::consts::PI * x / l, std::f64::consts::PI * y / l);
    let u = U_REF * sx.sin() * sx.sin() * (2.0 * sy).sin();
    let v = -U_REF * (2.0 * sx).sin() * sy.sin() * sy.sin();
    (u, v)
}

/// Initial temperature [K]. Uniform for `box`; `T_m + T_a cos(pi x/L)` for
/// `sutherland`, whose normal derivative vanishes on both x walls (so the
/// adiabatic wall is consistent with the interior at `t = 0`) and which is
/// y-independent (so the y walls are trivially adiabatic).
fn temperature(case: Case, uniform_t: bool, l: f64, x: f64) -> f64 {
    match case {
        Case::ClosedBox => P0 / (RHO0 * IdealGas::air().r_gas),
        Case::SutherlandBox => {
            if uniform_t {
                T_MEAN
            } else {
                T_MEAN + T_AMP * (std::f64::consts::PI * x / l).cos()
            }
        }
    }
}

// ── Invariants ───────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, Default)]
struct Invariants {
    mass: f64,
    mom: [f64; 3],
    energy: f64,
    kinetic: f64,
    internal: f64,
    /// Independently computed leading-order shear dissipation `Phi` at this
    /// instant. Diagnostic only — see the module docs.
    phi: f64,
    /// Min and max `mu` over owned cells [Pa.s], so the transport variation the
    /// case actually exercised is on the record rather than asserted.
    mu_lo: f64,
    mu_hi: f64,
    /// Min and max temperature over owned cells [K].
    t_lo: f64,
    t_hi: f64,
}

/// Sum the conserved invariants over owned cells, plus the independent
/// leading-order dissipation `Phi` and the realised transport range. Serial only
/// (one rank): `is_local_cell` is still honoured so the sum is correct if this is
/// ever run decomposed.
fn invariants(app: &App, mu: Option<f64>, visc: Viscosity) -> Invariants {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let gas = *app.get_resource_ref::<IdealGas>().unwrap();

    let [ni, nj, nk] = mesh.dims();
    let mut inv = Invariants {
        mu_lo: f64::INFINITY,
        mu_hi: f64::NEG_INFINITY,
        t_lo: f64::INFINITY,
        t_hi: f64::NEG_INFINITY,
        ..Default::default()
    };
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let v = mesh.cell_volume(c);
                let u = state.u[c];
                inv.mass += u.rho * v;
                inv.mom[0] += u.rho_u * v;
                inv.mom[1] += u.rho_v * v;
                inv.mom[2] += u.rho_w * v;
                inv.energy += u.rho_e * v;
                let ke = u.kinetic_energy();
                inv.kinetic += ke * v;
                inv.internal += (u.rho_e - ke) * v;
                let t = gas.cons_to_prim(&u).t;
                inv.t_lo = inv.t_lo.min(t);
                inv.t_hi = inv.t_hi.max(t);
                let m = visc.mu(t);
                inv.mu_lo = inv.mu_lo.min(m);
                inv.mu_hi = inv.mu_hi.max(m);
            }
        }
    }

    // ── Independent leading-order shear dissipation Phi ───────────────────────
    // Phi = mu * h_z * sum_faces [ (du)^2 + (dv)^2 ], interior faces weight 1,
    // no-slip wall faces weight 1/2 with ghost velocity = -interior. Neighbour
    // values are reconstructed here from the owned cells rather than read from
    // the ghost layer, so Phi does not depend on which RK substage last filled
    // the ghosts.
    //
    // DIAGNOSTIC ONLY. This is the `mu grad^2 u`-era estimate: it omits the
    // tangential and dilatational contributions to the real `tau : grad u` that
    // `viscous_face_flux` now assembles, so it is a magnitude cross-check on how
    // much energy the viscous terms moved, not an identity. The gated statement
    // is that *total* energy did not move.
    if let Some(mu) = mu {
        if mu != 0.0 {
            let hz = mesh.spacing(2, 0);
            let vel = |i: usize, j: usize| -> (f64, f64) {
                let c = mesh.idx(i, j, 0);
                let u = state.u[c];
                (u.rho_u / u.rho, u.rho_v / u.rho)
            };
            let mut sum = 0.0;
            // x-faces: interior ones, then the two no-slip walls.
            for j in 0..nj {
                for i in 0..ni {
                    let (u0, v0) = vel(i, j);
                    if i + 1 < ni {
                        let (u1, v1) = vel(i + 1, j);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else {
                        sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                    }
                }
                let (u0, v0) = vel(0, j);
                sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
            }
            // y-faces.
            for i in 0..ni {
                for j in 0..nj {
                    let (u0, v0) = vel(i, j);
                    if j + 1 < nj {
                        let (u1, v1) = vel(i, j + 1);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else {
                        sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                    }
                }
                let (u0, v0) = vel(i, 0);
                sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
            }
            inv.phi = mu * hz * sum;
        }
    }
    inv
}

// ── Run ──────────────────────────────────────────────────────────────────────

struct Sample {
    step: usize,
    time: f64,
    inv: Invariants,
}

/// Build the app for one case. Shared by `run_case` and `quick`, so the quick
/// self-check cannot drift away from what the matrix runs.
fn build_app(
    case: Case,
    n: usize,
    transport: Transport,
    uniform_t: bool,
    l: f64,
    dt: f64,
) -> (App, Viscosity) {
    let gas = IdealGas::air();
    let ic = move |x: Vec3| {
        let (u, v) = vortex_velocity(l, x[0], x[1]);
        let t = temperature(case, uniform_t, l, x[0]);
        let rho = P0 / (gas.r_gas * t);
        gas.prim_to_cons(&PrimVar::new(rho, u, v, 0.0, P0, t))
    };

    let h = l / n as f64;
    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [l, l, h],
        // FIELD's UniformMeshConfig gained `x_edges` (field `x_edges`, taken on
        // main @ 60df1b8); `None` on all three axes is the uniform spacing this
        // benchmark wants -- see README Sec. 7.4, which records that the graded
        // path is deliberately NOT exercised here.
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // Closed box in both cases: no-slip adiabatic on x and y, slip on the single
    // z cell. This is the only wall this repository has that is viscous at all.
    let bcs = BoundaryRegistry::default()
        .with_axis(0, NoSlipWall)
        .with_axis(1, NoSlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        // StructuredBoundaryPlugin applies the owner-only BC fill, which is what
        // the all-wall box needs.
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        // HLLC, not Rusanov: Rusanov's numerical viscosity ~ 0.5 rho a h would be
        // comparable to the physical mu at these parameters, which would mix
        // numerical and physical dissipation in the energy budget. Same reasoning
        // as the Poiseuille gate.
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            // A FIXED dt, identical across the mu sweep and across the resolution
            // ladder. This is what makes "drift scales with step count, not with
            // mu" a falsifiable statement: with a CFL-chosen dt, a larger mu
            // would shrink dt and confound dt-dependence with mu-dependence.
            fixed_dt: Some(dt),
            viscous: transport.viscous(),
            // No MUSCL: since main's `cfd-efvm-muscl-config-flag-and-clippy-retry`,
            // reconstruction is a PLUGIN choice rather than a `SolverConfig` field
            // (`SolverConfig` had `muscl: bool` removed; see its doc comment and
            // `cfd_solver::tests::muscl_is_a_plugin_choice_not_a_config_field`).
            // First-order HLLC is what this benchmark wants -- README §7.8 records
            // "one flux scheme, no reconstruction" as a weakness -- and not adding
            // `MusclPlugin` is now how that is expressed.
        }));
    let visc = match transport {
        Transport::Constant(mu) => Viscosity::Constant(mu),
        // Transport::Sutherland and Transport::Inviscid both leave
        // IdealGasPlugin's default Viscosity (Sutherland) in place; it is unused
        // when `viscous = false`.
        _ => Viscosity::Sutherland,
    };
    if let Transport::Constant(mu) = transport {
        app.add_resource(Viscosity::Constant(mu));
    }
    app.prepare();
    (app, visc)
}

#[allow(clippy::too_many_arguments)]
fn run_case(
    case: Case,
    n: usize,
    transport: Transport,
    uniform_t: bool,
    l: f64,
    dt: f64,
    steps: usize,
    sample_every: usize,
    max_seconds: f64,
) -> (Vec<Sample>, &'static str, f64) {
    let (mut app, visc) = build_app(case, n, transport, uniform_t, l, dt);
    let mu = transport.const_mu();
    let mut samples = vec![Sample { step: 0, time: 0.0, inv: invariants(&app, mu, visc) }];
    let started = Instant::now();
    let mut stop_reason = "completed";
    for s in 1..=steps {
        for _ in 0..STAGES {
            app.run();
        }
        if s % sample_every == 0 || s == steps {
            let time = app.get_resource_ref::<SolverState>().unwrap().time;
            samples.push(Sample { step: s, time, inv: invariants(&app, mu, visc) });
        }
        if started.elapsed().as_secs_f64() > max_seconds {
            stop_reason = "wall_clock_cap";
            let time = app.get_resource_ref::<SolverState>().unwrap().time;
            if samples.last().map(|x| x.step) != Some(s) {
                samples.push(Sample { step: s, time, inv: invariants(&app, mu, visc) });
            }
            break;
        }
    }

    // Non-physical state is a hard failure of the run, not a conservation result.
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        if !state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0 && u.rho_e.is_finite()) {
            stop_reason = "non_physical";
        }
    }
    (samples, stop_reason, started.elapsed().as_secs_f64())
}

/// The **inviscid twin**: the identical case, resolution, `dt`, step count and
/// initial condition with `viscous = false`, returning its final `d_KE / E0` and
/// its stop reason.
///
/// This is the baseline the power guard subtracts. See the module docs: without
/// it, the reversible kinetic<->internal pressure-work exchange of a closed box
/// at `M ~ 0.1` is indistinguishable from viscous dissipation, and the guard
/// cannot fail. Run in-process rather than as a separate matrix case so a record
/// is always self-contained and the two trajectories can never be mismatched.
#[allow(clippy::too_many_arguments)]
fn inviscid_twin_d_ke(
    case: Case,
    n: usize,
    uniform_t: bool,
    l: f64,
    dt: f64,
    steps: usize,
    max_seconds: f64,
) -> (f64, &'static str) {
    let (samples, stop_reason, _) = run_case(
        case,
        n,
        Transport::Inviscid,
        uniform_t,
        l,
        dt,
        steps,
        // One sample at the end is all the baseline needs.
        steps.max(1),
        max_seconds,
    );
    let i0 = samples[0].inv;
    let i1 = samples.last().expect("at least one sample").inv;
    ((i1.kinetic - i0.kinetic) / i0.energy, stop_reason)
}

// ── Scaling fit ──────────────────────────────────────────────────────────────

/// Least-squares slope of `ln|drift|` against `ln(step)`, over samples with a
/// non-zero drift. `q ~ 1` is a linear-in-step accumulation (a source-term
/// defect, or worst-case correlated round-off); `q ~ 0.5` is a random walk.
fn step_exponent(samples: &[Sample], pick: impl Fn(&Invariants) -> f64) -> Option<f64> {
    let i0 = pick(&samples[0].inv);
    let pts: Vec<(f64, f64)> = samples
        .iter()
        .skip(1)
        .filter_map(|s| {
            let d = (pick(&s.inv) - i0).abs();
            if d > 0.0 && s.step > 0 {
                Some(((s.step as f64).ln(), d.ln()))
            } else {
                None
            }
        })
        .collect();
    if pts.len() < 3 {
        return None;
    }
    let m = pts.len() as f64;
    let sx: f64 = pts.iter().map(|p| p.0).sum();
    let sy: f64 = pts.iter().map(|p| p.1).sum();
    let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
    let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
    Some((m * sxy - sx * sy) / (m * sxx - sx * sx))
}

// ── CLI ──────────────────────────────────────────────────────────────────────

struct Args {
    case: String,
    n: usize,
    transport: Transport,
    uniform_t: bool,
    edge: Option<f64>,
    dt: f64,
    steps: usize,
    sample_every: usize,
    out: Option<String>,
    label: String,
    max_seconds: f64,
}

fn parse_args() -> Args {
    let mut a = Args {
        case: "box".to_owned(),
        n: 64,
        transport: Transport::Constant(MU0),
        uniform_t: false,
        edge: None,
        dt: 1.0e-5,
        steps: 2000,
        sample_every: 10,
        out: None,
        label: String::new(),
        max_seconds: 900.0,
    };
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        let next = |i: usize| -> String {
            argv.get(i + 1).cloned().unwrap_or_else(|| panic!("{} needs a value", argv[i]))
        };
        match argv[i].as_str() {
            "--case" => {
                a.case = next(i);
                i += 1;
            }
            "--n" => {
                a.n = next(i).parse().expect("--n");
                i += 1;
            }
            "--mu" => {
                let s = next(i);
                a.transport = match s.as_str() {
                    "inviscid" => Transport::Inviscid,
                    "sutherland" => Transport::Sutherland,
                    "mu0" => Transport::Constant(MU0),
                    other => Transport::Constant(
                        other.parse::<f64>().expect("--mu: number | inviscid | sutherland | mu0"),
                    ),
                };
                i += 1;
            }
            // Control knob for the sutherland case: hold T uniform, so mu is
            // uniform too and the case degenerates to the one the constant-mu
            // gate already covers. Isolates the mu(T)-variation from everything
            // else about the micro box.
            "--uniform-t" => a.uniform_t = true,
            // Domain edge length [m], overriding the per-case default. The only
            // user is the `sut_macro` diagnostic, which runs the sutherland case
            // at L = 1 m to show that air's own mu(T) is below the round-off
            // floor at laboratory scale (see L_SUT's doc comment).
            "--edge" => {
                a.edge = Some(next(i).parse().expect("--edge"));
                i += 1;
            }
            "--dt" => {
                a.dt = next(i).parse().expect("--dt");
                i += 1;
            }
            "--steps" => {
                a.steps = next(i).parse().expect("--steps");
                i += 1;
            }
            "--sample-every" => {
                a.sample_every = next(i).parse().expect("--sample-every");
                i += 1;
            }
            "--out" => {
                a.out = Some(next(i));
                i += 1;
            }
            "--label" => {
                a.label = next(i);
                i += 1;
            }
            "--max-seconds" => {
                a.max_seconds = next(i).parse().expect("--max-seconds");
                i += 1;
            }
            other => panic!("unknown argument {other:?}"),
        }
        i += 1;
    }
    a
}

// ── Quick self-check (no sweep driver, no Mac) ────────────────────────────────

/// `--case quick`: the smallest run that exercises the gated statement, in a few
/// seconds on one core and with no sweep driver and no Mac. 32x32 closed
/// adiabatic box, constant `mu0`, 200 steps, plus the same box under Sutherland
/// `mu(T)` across the temperature gradient, each with its inviscid twin.
///
/// Returns `true` only if **both** cases clear the band AND the power guard AND
/// completed. This is the one path in this binary that reports its verdict
/// through the **exit code**, so it can be wired into `validation/run.sh` as a
/// seconds-long regression gate; the full matrix reports through JSON instead
/// (see `main`'s closing comment).
fn quick() -> bool {
    println!("bench_viscous_conservation --case quick");
    println!("closed no-slip adiabatic box, 32x32, 200 TVD-RK3 steps\n");
    let mut all_ok = true;
    for (name, case, transport, dt) in [
        ("box  constant mu0 ", Case::ClosedBox, Transport::Constant(MU0), 1.0e-5f64),
        ("sut  sutherland   ", Case::SutherlandBox, Transport::Sutherland, 3.0e-11f64),
    ] {
        let n = 32usize;
        let steps = 200usize;
        let (samples, stop_reason, secs) =
            run_case(case, n, transport, false, case.edge(), dt, steps, steps, 600.0);
        let i0 = samples[0].inv;
        let i1 = samples.last().unwrap().inv;
        let tol = band(n * n, steps);
        let de = (i1.energy - i0.energy) / i0.energy;
        let dke = (i1.kinetic - i0.kinetic) / i0.energy;
        let die = (i1.internal - i0.internal) / i0.energy;
        let (dke_twin, twin_stop) =
            inviscid_twin_d_ke(case, n, false, case.edge(), dt, steps, 600.0);
        let dke_visc = dke - dke_twin;
        let power = dke_visc.abs() / tol;
        println!("{name}  (L = {:.3e} m, dt = {dt:.3e} s)", case.edge());
        println!("    mu range over cells  = {:.6e} .. {:.6e} Pa.s", i0.mu_lo, i0.mu_hi);
        println!("    T  range over cells  = {:.2} .. {:.2} K", i0.t_lo, i0.t_hi);
        println!("    band (pre-registered)= {tol:.6e}");
        println!("    d_mass   / mass0     = {:+.6e}", (i1.mass - i0.mass) / i0.mass);
        println!("    d_energy / E0        = {de:+.6e}   <-- gated");
        println!("    d_kinetic/ E0        = {dke:+.6e}   (raw)");
        println!("    d_internal/E0        = {die:+.6e}   <-- absorbs the kinetic loss");
        println!("    d_KE inviscid twin   = {dke_twin:+.6e}   ({twin_stop})");
        println!("    d_KE viscous only    = {dke_visc:+.6e}");
        println!("    power |d_KE_visc|/bnd= {power:.3e}  (need >= {SNR_MIN:.0e})");
        let ok = de.abs() <= tol
            && power >= SNR_MIN
            && stop_reason == "completed"
            && twin_stop == "completed";
        all_ok &= ok;
        println!("    verdict              = {}  ({secs:.1} s, {stop_reason})\n", if ok { "PASS" } else { "NOT PASS" });
    }
    println!("  Total energy holds to round-off while the viscous terms move");
    println!("  >= 1e3 bands' worth of energy from kinetic to internal, net of");
    println!("  the inviscid twin. That transfer is the tau : grad u the");
    println!("  pre-2026-12 operator discarded.");
    println!("\n  quick gate = {}", if all_ok { "PASS" } else { "FAIL" });
    all_ok
}

// ── main ─────────────────────────────────────────────────────────────────────

fn main() {
    let a = parse_args();
    if a.case == "quick" {
        // The one path that reports through the exit code, so run.sh can gate on
        // it. `set -e` then catches a viscous-conservation regression in seconds.
        if !quick() {
            std::process::exit(1);
        }
        return;
    }
    let case = match a.case.as_str() {
        "box" => Case::ClosedBox,
        "sutherland" => Case::SutherlandBox,
        other => panic!("--case must be box | sutherland | quick (got {other:?})"),
    };
    let label = if a.label.is_empty() {
        format!("{}_n{}_{}", case.name(), a.n, a.transport.label().replace('.', "p"))
    } else {
        a.label.clone()
    };

    println!(
        "bench_viscous_conservation :: case={} N={} transport={} uniform_t={} dt={:.6e} steps={}",
        case.name(),
        a.n,
        a.transport.label(),
        a.uniform_t,
        a.dt,
        a.steps
    );


    let l = a.edge.unwrap_or_else(|| case.edge());
    let (samples, stop_reason, secs) = run_case(
        case,
        a.n,
        a.transport,
        a.uniform_t,
        l,
        a.dt,
        a.steps,
        a.sample_every,
        a.max_seconds,
    );

    let n_cells = a.n * a.n;
    let last = samples.last().expect("at least one sample");
    let n_done = last.step;
    let tol = band(n_cells, n_done.max(1));
    let i0 = samples[0].inv;
    let i1 = last.inv;

    // Reference scales. Mass and energy normalise by their own initial value.
    // Momentum normalises by max(|initial|, rho_mean U_ref V): in this closed box
    // the initial momentum is identically zero (the cellular vortex integrates to
    // zero), so a self-normalisation is undefined and a momentum *scale* is the
    // only honest denominator.
    let volume = l * l * (l / a.n as f64);
    let rho_mean = i0.mass / volume.max(f64::MIN_POSITIVE);
    let mom_ref = (rho_mean * U_REF * volume).max(1e-300);
    let rel = |v1: f64, v0: f64, refv: f64| (v1 - v0) / refv;

    let d_mass = rel(i1.mass, i0.mass, i0.mass);
    let d_mom = [
        rel(i1.mom[0], i0.mom[0], i0.mom[0].abs().max(mom_ref)),
        rel(i1.mom[1], i0.mom[1], i0.mom[1].abs().max(mom_ref)),
        rel(i1.mom[2], i0.mom[2], i0.mom[2].abs().max(mom_ref)),
    ];
    let d_energy = rel(i1.energy, i0.energy, i0.energy);
    let d_ke = rel(i1.kinetic, i0.kinetic, i0.energy);
    let d_ie = rel(i1.internal, i0.internal, i0.energy);

    // Trapezoid integral of the independent dissipation Phi over the samples.
    // Diagnostic only (see module docs).
    let mut phi_int = 0.0;
    for w in samples.windows(2) {
        phi_int += 0.5 * (w[0].inv.phi + w[1].inv.phi) * (w[1].time - w[0].time);
    }
    let phi_ratio = if phi_int != 0.0 { -(i1.energy - i0.energy) / phi_int } else { f64::NAN };

    let q_mass = step_exponent(&samples, |i| i.mass);
    let q_mom = step_exponent(&samples, |i| i.mom[0]);
    let q_energy = step_exponent(&samples, |i| i.energy);

    // ── Verdict ──────────────────────────────────────────────────────────────
    // Gated: mass and total energy. Momentum is measured and reported but NOT
    // gated — the walls exert a reaction force, so it is not an invariant of the
    // continuum problem either (module docs).
    //
    // A viscous case must additionally clear the pre-registered power guard, or
    // it reads INCONCLUSIVE rather than PASS: satisfying a round-off band proves
    // nothing if the viscous terms moved nothing.
    let mut fails: Vec<String> = Vec::new();
    let mut check = |name: &str, v: f64| {
        if !(v.abs() <= tol) {
            fails.push(format!("{name} {v:+.6e} outside +/-{tol:.6e}"));
        }
    };
    check("mass", d_mass);
    check("energy", d_energy);

    // The inviscid twin, and the viscous-only kinetic loss it isolates.
    let power_required = a.transport.can_dissipate();
    let (d_ke_inviscid, twin_stop) = if power_required {
        inviscid_twin_d_ke(case, a.n, a.uniform_t, l, a.dt, a.steps, a.max_seconds)
    } else {
        (0.0, "not_run")
    };
    let d_ke_visc = d_ke - d_ke_inviscid;
    let power = d_ke_visc.abs() / tol;
    let underpowered = power_required && !(power >= SNR_MIN);

    let incomplete = stop_reason != "completed"
        || n_done < a.steps
        || (power_required && twin_stop != "completed");
    // A capped or non-physical run is NEVER quoted as a PASS.
    let verdict = if incomplete {
        "INCOMPLETE"
    } else if !fails.is_empty() {
        "FAIL"
    } else if underpowered {
        "INCONCLUSIVE"
    } else {
        "PASS"
    };

    println!("\n  domain edge L         = {l:.6e} m");
    println!("  cells                 = {n_cells}  ({} x {})", a.n, a.n);
    println!("  completed steps       = {n_done} / {}", a.steps);
    println!("  t_final               = {:.6e} s", last.time);
    println!("  T range (t=0)         = {:.3} .. {:.3} K", i0.t_lo, i0.t_hi);
    println!("  mu range (t=0)        = {:.6e} .. {:.6e} Pa.s", i0.mu_lo, i0.mu_hi);
    println!(
        "  mu_hi/mu_lo (t=0)     = {:.6}",
        if i0.mu_lo > 0.0 { i0.mu_hi / i0.mu_lo } else { f64::NAN }
    );
    println!("  band (pre-registered) = {tol:.6e}");
    println!(
        "  d_mass   / mass0      = {d_mass:+.6e}   per step {:+.6e}",
        d_mass / n_done.max(1) as f64
    );
    println!(
        "  d_mom_x  / p_ref      = {:+.6e}   (reported, not gated)",
        d_mom[0]
    );
    println!("  d_mom_y  / p_ref      = {:+.6e}   (reported, not gated)", d_mom[1]);
    println!("  d_mom_z  / p_ref      = {:+.6e}   (reported, not gated)", d_mom[2]);
    println!(
        "  d_energy / E0         = {d_energy:+.6e}   per step {:+.6e}",
        d_energy / n_done.max(1) as f64
    );
    println!("  d_kinetic/ E0         = {d_ke:+.6e}   (raw: viscous + pressure work)");
    println!("  d_internal/E0         = {d_ie:+.6e}");
    println!("  d_KE inviscid twin    = {d_ke_inviscid:+.6e}   (stop_reason={twin_stop})");
    println!("  d_KE viscous only     = {d_ke_visc:+.6e}   (raw - twin)");
    println!(
        "  power |d_KE_visc|/band= {power:.6e}   (required >= {SNR_MIN:.0e}: {})",
        if power_required { "yes" } else { "no, control" }
    );
    println!("  -dE / int(Phi dt)     = {phi_ratio:.6}   (diagnostic only)");
    println!("  step exponent q       = mass {q_mass:?} mom_x {q_mom:?} energy {q_energy:?}");
    println!("  gated                 = mass, energy (momentum reported only: wall reaction force)");
    println!("  wall clock            = {secs:.1} s  stop_reason={stop_reason}");
    for f in &fails {
        println!("  FAIL: {f}");
    }
    if underpowered {
        println!("  INCONCLUSIVE: power {power:.3e} < {SNR_MIN:.0e} — net of the inviscid twin,");
        println!("  the viscous terms moved too little energy for the band to discriminate.");
        println!("  Not quoted as a PASS.");
    }
    println!("\n  verdict = {verdict}");

    if let Some(path) = &a.out {
        if let Some(dir) = std::path::Path::new(path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        let mut j = String::new();
        j.push_str("{\n");
        j.push_str(&format!("  \"label\": \"{label}\",\n"));
        j.push_str(&format!("  \"case\": \"{}\",\n", case.name()));
        j.push_str(&format!("  \"edge_l\": {l:.17e},\n"));
        j.push_str(&format!("  \"n\": {},\n", a.n));
        j.push_str(&format!("  \"n_cells\": {n_cells},\n"));
        j.push_str(&format!("  \"transport\": \"{}\",\n", a.transport.label()));
        j.push_str(&format!("  \"uniform_t\": {},\n", a.uniform_t));
        j.push_str(&format!(
            "  \"mu\": {},\n",
            match a.transport.const_mu() {
                Some(m) => format!("{m:.17e}"),
                None => "null".to_owned(),
            }
        ));
        j.push_str(&format!("  \"mu_lo0\": {:.17e},\n", i0.mu_lo));
        j.push_str(&format!("  \"mu_hi0\": {:.17e},\n", i0.mu_hi));
        j.push_str(&format!("  \"t_lo0\": {:.17e},\n", i0.t_lo));
        j.push_str(&format!("  \"t_hi0\": {:.17e},\n", i0.t_hi));
        j.push_str(&format!("  \"viscous\": {},\n", a.transport.viscous()));
        j.push_str(&format!("  \"dt\": {:.17e},\n", a.dt));
        j.push_str(&format!("  \"steps_requested\": {},\n", a.steps));
        j.push_str(&format!("  \"steps_done\": {n_done},\n"));
        j.push_str(&format!("  \"t_final\": {:.17e},\n", last.time));
        j.push_str(&format!("  \"band\": {tol:.17e},\n"));
        j.push_str(&format!("  \"band_k\": {BAND_K},\n"));
        j.push_str(&format!("  \"snr_min\": {SNR_MIN:.17e},\n"));
        j.push_str(&format!("  \"stages\": {STAGES},\n"));
        j.push_str(&format!("  \"mass0\": {:.17e},\n", i0.mass));
        j.push_str(&format!("  \"energy0\": {:.17e},\n", i0.energy));
        j.push_str(&format!(
            "  \"mom0\": [{:.17e}, {:.17e}, {:.17e}],\n",
            i0.mom[0], i0.mom[1], i0.mom[2]
        ));
        j.push_str(&format!("  \"mom_ref\": {mom_ref:.17e},\n"));
        j.push_str(&format!("  \"d_mass\": {d_mass:.17e},\n"));
        j.push_str(&format!(
            "  \"d_mom\": [{:.17e}, {:.17e}, {:.17e}],\n",
            d_mom[0], d_mom[1], d_mom[2]
        ));
        j.push_str(&format!("  \"d_energy\": {d_energy:.17e},\n"));
        j.push_str(&format!("  \"d_kinetic\": {d_ke:.17e},\n"));
        j.push_str(&format!("  \"d_internal\": {d_ie:.17e},\n"));
        j.push_str(&format!("  \"d_kinetic_inviscid_twin\": {d_ke_inviscid:.17e},\n"));
        j.push_str(&format!("  \"d_kinetic_viscous_only\": {d_ke_visc:.17e},\n"));
        j.push_str(&format!("  \"twin_stop_reason\": \"{twin_stop}\",\n"));
        j.push_str(&format!("  \"power\": {power:.17e},\n"));
        j.push_str(&format!("  \"power_required\": {power_required},\n"));
        j.push_str(&format!("  \"phi_integral\": {phi_int:.17e},\n"));
        j.push_str(&format!("  \"minus_dE_over_phi_integral\": {phi_ratio:.17e},\n"));
        j.push_str(&format!(
            "  \"q_step\": {{\"mass\": {}, \"mom_x\": {}, \"energy\": {}}},\n",
            q_mass.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
            q_mom.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
            q_energy.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
        ));
        j.push_str("  \"gated_momentum\": false,\n");
        j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
        j.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
        j.push_str(&format!("  \"wall_seconds\": {secs:.3},\n"));
        j.push_str(&format!("  \"host\": \"{}\",\n", host_name()));
        j.push_str(&format!("  \"target\": \"{}\",\n", target_triple()));
        j.push_str(&format!(
            "  \"fails\": [{}],\n",
            fails.iter().map(|f| format!("\"{f}\"")).collect::<Vec<_>>().join(", ")
        ));
        j.push_str("  \"series\": [\n");
        let rows: Vec<String> = samples
            .iter()
            .map(|s| {
                format!(
                    "    {{\"step\": {}, \"time\": {:.17e}, \"d_mass\": {:.17e}, \"d_mom_x\": {:.17e}, \"d_mom_y\": {:.17e}, \"d_energy\": {:.17e}, \"d_kinetic\": {:.17e}, \"d_internal\": {:.17e}, \"phi\": {:.17e}}}",
                    s.step,
                    s.time,
                    (s.inv.mass - i0.mass) / i0.mass,
                    (s.inv.mom[0] - i0.mom[0]) / i0.mom[0].abs().max(mom_ref),
                    (s.inv.mom[1] - i0.mom[1]) / i0.mom[1].abs().max(mom_ref),
                    (s.inv.energy - i0.energy) / i0.energy,
                    (s.inv.kinetic - i0.kinetic) / i0.energy,
                    (s.inv.internal - i0.internal) / i0.energy,
                    s.inv.phi,
                )
            })
            .collect();
        j.push_str(&rows.join(",\n"));
        j.push_str("\n  ]\n}\n");
        std::fs::write(path, j).expect("write json");
        println!("wrote {path}");
    }

    // Deliberately exits 0 even on FAIL/INCONCLUSIVE: the matrix's evidence is
    // the per-case JSON, written the instant each case ends, and a batch of cases
    // run behind one `mac-run` invocation must not lose the records of the cases
    // that finished because a later one left its band. `sweep.py --run` and
    // `--plot` read those verdicts and are the stages that exit non-zero on any
    // non-PASS gated case; `--case quick` exits non-zero directly, and is what
    // validation/run.sh gates on.
}

/// Host name, for the provenance field of the JSON record. Timing and
/// round-off-floor numbers are platform-dependent, so every record says where it
/// was measured.
fn host_name() -> String {
    std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .ok()
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| {
            std::process::Command::new("hostname")
                .output()
                .ok()
                .and_then(|o| String::from_utf8(o.stdout).ok())
                .map(|s| s.trim().to_owned())
                .unwrap_or_else(|| "unknown".to_owned())
        })
}

fn target_triple() -> &'static str {
    // Enough to distinguish the Macs (aarch64-apple-darwin) from elizabeth-hpc
    // (x86_64-unknown-linux-gnu), which is all the provenance field needs.
    if cfg!(all(target_arch = "aarch64", target_os = "macos")) {
        "aarch64-apple-darwin"
    } else if cfg!(all(target_arch = "x86_64", target_os = "linux")) {
        "x86_64-unknown-linux-gnu"
    } else if cfg!(target_os = "macos") {
        "x86_64-apple-darwin"
    } else {
        "unknown"
    }
}

/// Keep `sutherland_viscosity` referenced so the band derivation's quoted
/// `mu(200 K)` / `mu(700 K)` figures are checkable from one call.
#[allow(dead_code)]
fn sutherland_span() -> (f64, f64) {
    (sutherland_viscosity(T_MEAN - T_AMP), sutherland_viscosity(T_MEAN + T_AMP))
}
