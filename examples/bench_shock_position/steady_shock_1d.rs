//! **Kitamura's 1-D steady-shock stability test** — a stationary normal shock
//! held inside one cell at shock-position parameter `ε = 0.0, 0.1, … 0.9`, run
//! to convergence at `M₀ = 1.5, 3, 6, 10, 20` for each flux and limiter.
//!
//! # The test, from the primary source
//!
//! Kitamura, Roe & Ismail, *Evaluation of Euler Fluxes for Hypersonic Flow
//! Computations*, AIAA J. **47**(1):44–53 (2009), `doi:10.2514/1.33735`, §III.A
//! "One-Dimensional Problem: Steady Normal Shock". Text read from the extracted
//! PDF in the Chief-of-Staff literature drop
//! (`cfd_literature/nas_txt/[AIAA Journal 2009-jan vol. 47 iss. 1] …`).
//!
//! The paper's abstract states the finding this case exists to exercise:
//!
//! > It is found here that there are at least two kinds of shock instabilities:
//! > one is one-dimensional and the other is multidimensional. […] The
//! > appearance of these instabilities depends on the relative positioning of
//! > the shock on the grid.
//!
//! The existing `bench_carbuncle` pair gates the *multidimensional* mode (Quirk's
//! duct, and the 2-D bow shock on the cylinder). This case is the missing
//! **one-dimensional** mode, which no amount of multidimensional dissipation
//! fixes: "such dissipation has no effect on the one-dimensional mode".
//!
//! ## Set-up, verbatim from §III.A
//!
//! > The grid comprises 50 equally spaced cells, as in Fig. 1, with initial
//! > conditions for left (L: i ≤ 12) and right (R: i ≥ 14):
//!
//! ```text
//! u_L = [ 1,      1, 0, 1/(γ(γ−1)M₀²) + 1/2        ]ᵗ
//! u_R = [ f(M₀),  1, 0, g(M₀)/(γ(γ−1)M₀²) + 1/(2 f(M₀)) ]ᵗ
//!
//! f(M₀) = [ 2/((γ+1)M₀²) + (γ−1)/(γ+1) ]⁻¹      (density ratio ρ_R/ρ_L)
//! g(M₀) = [ 2γM₀² − (γ−1) ] / (γ+1)             (pressure ratio p_R/p_L)
//! ```
//!
//! So the non-dimensionalisation is `ρ_L = 1`, `u_L = 1`, `p_L = 1/(γM₀²)` —
//! i.e. `a_L = 1/M₀` and the mass flux `ρu` is exactly `1` on **both** sides.
//! `f` and `g` are the Rankine–Hugoniot density and pressure ratios.
//!
//! > The internal shock conditions (M: i = 13) are as follows: 1) The density is
//! > given as `ρ_M = ε ρ_L + (1−ε) ρ_R` where the shock-position parameter
//! > `ε = 0.0, 0.1, … 0.9`. 2) The other variables are calculated based on `ρ_M`
//! > so that all variables lie on the Hugoniot curve, connected to `u_L` and
//! > `u_R`.
//!
//! The paper's own footnote on that second clause is why this example carries
//! **two** internal-state rules, selectable with `--internal`:
//!
//! > Though there are some alternative ways to determine internal shock states
//! > [e.g., all the primitive variables can be given as `u_M = ε u_L + (1−ε) u_R`],
//! > we confirmed that these have minor effects on our conclusions.
//!
//! * `--internal hugoniot` (default) is the paper's own prescription: `ρ_M` as
//!   above, `p_M` from the Hugoniot curve through `u_L`
//!   `p_M/p_L = (k r − 1)/(k − r)` with `r = ρ_M/ρ_L`, `k = (γ+1)/(γ−1)`,
//!   and `u_M = m/ρ_M` with `m² = (p_M − p_L)/(1/ρ_L − 1/ρ_M)` from mass +
//!   momentum. Note that `m ≠ 1` for `0 < ε`, which is the paper's own opening
//!   observation: a Hugoniot intermediate state "does not preserve mass flux
//!   inside the shock".
//! * `--internal primitive` is the footnote's alternative, a linear blend of
//!   `(ρ, u, p)`.
//!
//! Running both is how this example *checks* the footnote's claim rather than
//! taking it on trust; the README records the comparison.
//!
//! ## Boundary conditions, Eq. (6)
//!
//! > At the outflow boundary, we prescribe the mass flux at the ghost cell
//! > (i = imax + 1): `ρu|_{imax+1,j} = ρ₀u₀ = 1` for the mass in the whole
//! > computational domain to remain constant and for the shock to be fixed at
//! > the same position; meanwhile, other values are simply extrapolated (e.g.,
//! > `ρ_{imax+1,j} = ρ_{imax,j}`). […] this set of the outflow boundary
//! > conditions mimics the situation in which a normal shock sits in front of a
//! > wall constantly.
//!
//! That is [`FixedMassFluxOutflow`] below — the one piece of physics this case
//! needs that `field_efvm_boundary` does not ship. The inflow ghost holds `u_L`
//! exactly ([`FixedState`]); `SupersonicInflow` would round-trip through
//! `T = p/(ρR)` with air's `R`, which is harmless but not bit-exact in these
//! non-dimensional units.
//!
//! ## Run length and CFL, Table 1
//!
//! > Then the computations are conducted until when time steps multiplied by the
//! > CFL number reached 20,000 (e.g., 100,000 steps with CFL = 0.2), and the CFL
//! > number is chosen depending on `M₀`, as in Table 1
//!
//! | `M₀`  | 1.5–6.0 | 10.0 | 20.0 |
//! |-------|---------|------|------|
//! | CFL   | 0.5     | 0.2  | 0.1  |
//!
//! so 40,000 / 100,000 / 200,000 steps respectively. Those CFL numbers were
//! chosen for the EC-Roe scheme's stability limit, not ours, but they are
//! reproduced here so the run length matches the paper's.
//!
//! **Time integration.** The paper is first order in time. This example uses the
//! production SSP-RK3 integrator for *every* cell of the matrix, so that the
//! only thing varying across the limiter dimension is the spatial
//! reconstruction. The quantity measured is a steady state, which the time
//! integrator does not set; what it does set is the stability limit, and RK3 is
//! stable at all three CFLs above.
//!
//! # What is gated, and what is only recorded
//!
//! Figure 2 of the paper — the per-`(ε, M₀)` stable/unstable map for its 12
//! fluxes — is an **image**; the text extraction returns only its caption, and
//! the AIAA PDF is paywalled for a re-render. So the cell-by-cell expectations
//! here are taken from the paper's **prose** findings, which are quotable, and
//! nothing is gated on a number read off a figure.
//!
//! Neither HLLC nor Rusanov is among the paper's 12 fluxes. For HLLC the
//! published expectation is Kitamura's own, in his later author-hosted preprint
//! (*Assessment of SLAU2 …*, Computers & Fluids 2016, §3.1.1, already cited by
//! `bench_carbuncle`): *"HLLC behaved like Roe, as expected (but not actually
//! tested thus far)."*
//!
//! * **K-A1 — low-Mach stability.** §III.A finding 1: "The other schemes are
//!   stable only for low Mach numbers (`M₀ < 2.0`, except for AUSM and AUSM-up
//!   schemes) or for particular shock positions." So at `M₀ = 1.5` **every** `ε`
//!   must converge, for every flux and limiter. **PASS if `M₀ = 1.5` is STABLE.**
//! * **K-A2 — a converged shock must not have moved.** The paper's unstable mode
//!   can end with the shock "wiped out", at which point "the residual suddenly
//!   drops to the machine-zero level" — a converged residual on an empty grid.
//!   So any cell recorded STABLE must additionally still hold a shock within
//!   `±1` cell of its initial position, with the outflow density within 1 % of
//!   `ρ_R`. **PASS if (not STABLE) or (|drift| ≤ 1 cell and |ρ_out/ρ_R − 1| ≤ 0.01).**
//! * **K-A4 — no non-physical state.** A NaN, a non-positive density or a
//!   non-positive pressure at any recorded step is an automatic **FAIL**. The
//!   paper's instability is an oscillation, not a blow-up ("at no stage […] does
//!   the code blow up", Quirk on the same family of failures), so a blow-up is
//!   a defect in this tier rather than a reproduction of the paper.
//!
//! A cell PASSes when K-A2 and K-A4 hold, and additionally K-A1 when `M₀ < 2`.
//!
//! **Recorded, not gated** (because Fig. 2 is unreadable, so there is no
//! per-cell published answer to compare against at `M₀ ≥ 3`):
//! STABLE/UNSTABLE itself, the orders of residual reduction, the growth of the
//! post-shock perturbation, and the shock drift. Instability at `M₀ ≥ 3` for
//! some `ε` is what the paper leads one to *expect* of a Roe-like flux; getting
//! it is not a PASS and not getting it is not a FAIL. Both outcomes are
//! reported, and the README states which we measured.
//!
//! # Diagnostics
//!
//! * `res_orders = log₁₀(res₀ / res_tail)`, with `res` the RMS of the per-step
//!   density change over the 50 owned cells (the same residual definition
//!   `bench_carbuncle`'s cylinder gate uses) and `res_tail` the **maximum** over
//!   the final 10 % of samples. The maximum, not the last value, because the
//!   paper's AUSM `ε = 0.7` case converged to `O(10⁻¹¹)` and *then* destabilised
//!   at 10,000 steps; a last-value criterion would call a case like that stable
//!   if it happened to be at the bottom of a cycle. STABLE iff
//!   `res_orders ≥ 3`, which is the paper's own criterion: "If the L2-norm of
//!   density residual dropped at least 3 orders of magnitude, the computation is
//!   stable".
//! * `pert` — the goal's "growth of the post-shock perturbation". The post-shock
//!   state is uniform `u_R` by construction, so
//!   `P(n) = max_{i ∈ [20,49]} |ρᵢ(n) − ρ_R| / ρ_R` is identically zero at
//!   `n = 0` and measures only numerical noise thereafter. Reported as
//!   `pert_early` (at 1 % of the run), `pert_max`, `pert_final`, and
//!   `pert_growth = pert_final / pert_early`.
//! * `drift_cells` — final captured-shock position minus initial, in cells, from
//!   `field_efvm_diag::locate_front` with `FrontRule::HalfJumpCrossing` on density at
//!   the half-jump level `ρ_L + ½(ρ_R − ρ_L)`. The pre-shock state is at low `x`
//!   and the post-shock at high `x`, which is the direction that rule scans.
//!
//! # Run
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_shock_position_1d -- \
//!     --mach 1.5,3,6,10,20 --flux hllc,rusanov --limiter none,minmod,mc \
//!     --csv examples/bench_shock_position/out/shock_position.csv
//! ```
//!
//! The full matrix is 10 ε × 5 `M₀` × 2 fluxes × 3 limiters = 300 runs. Slice it
//! with `--mach`/`--flux`/`--limiter` and concatenate the CSVs; `sweep.py` does
//! that and draws the ε–M₀ maps.

use field_efvm_boundary::{BoundaryCondition, BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_diag::{locate_front, FrontRule, Row, SearchWindow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    ReconstructionConfig, SlopeLimiter, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::fmt::Write as _;
use std::time::Instant;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058; // matches IdealGas::air(); only enters temperature
const NCELL: usize = 50;
/// 0-based index of the cell holding the shock's internal state. The paper's
/// 1-based `i = 13` with L at `i ≤ 12` and R at `i ≥ 14`.
const I_SHOCK: usize = 12;
/// 0-based start of the post-shock perturbation window: eight cells clear of
/// the shock cell, running to the outflow.
const I_POST_LO: usize = 20;

// ─── Benchmark-local boundary conditions ─────────────────────────────────────

/// Hold a prescribed conserved state in the ghost cell. Used for the inflow,
/// which is the freestream `u_L` exactly.
struct FixedState(ConsVar);
impl BoundaryCondition for FixedState {
    fn ghost(&self, _interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        self.0
    }
    fn name(&self) -> &'static str {
        "FixedState"
    }
}

/// Kitamura 2009 Eq. (6): prescribe the **mass flux** in the outflow ghost and
/// extrapolate everything else from the interior. This is what pins the shock:
/// total mass in the domain is conserved, so the shock cannot drift the way it
/// would under a plain wall (where "the shock goes upstream, of course, until it
/// reaches the inflow boundary") or under a plain zero-gradient outflow (where
/// "the outflow boundary no longer behaves as the wall and different results are
/// obtained").
struct FixedMassFluxOutflow {
    /// `ρ₀u₀`, which is `1` in the paper's non-dimensionalisation.
    rho_u: f64,
}
impl BoundaryCondition for FixedMassFluxOutflow {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        let mut g = *interior;
        g.rho_u = self.rho_u;
        g
    }
    fn name(&self) -> &'static str {
        "FixedMassFluxOutflow"
    }
}

// ─── Rankine–Hugoniot and the internal state ─────────────────────────────────

/// `f(M₀) = ρ_R/ρ_L`, Eq. (4b).
fn rh_density_ratio(m: f64) -> f64 {
    1.0 / (2.0 / ((GAMMA + 1.0) * m * m) + (GAMMA - 1.0) / (GAMMA + 1.0))
}

/// `g(M₀) = p_R/p_L`, Eq. (4b).
fn rh_pressure_ratio(m: f64) -> f64 {
    (2.0 * GAMMA * m * m - (GAMMA - 1.0)) / (GAMMA + 1.0)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Internal {
    /// Paper's prescription: on the Hugoniot curve through `u_L`.
    Hugoniot,
    /// Footnote's alternative: linear blend of the primitives.
    Primitive,
}

impl Internal {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "hugoniot" => Some(Internal::Hugoniot),
            "primitive" => Some(Internal::Primitive),
            _ => None,
        }
    }
    fn label(self) -> &'static str {
        match self {
            Internal::Hugoniot => "hugoniot",
            Internal::Primitive => "primitive",
        }
    }
}

/// The three primitive states `(ρ, u, p)` of the initial condition.
#[derive(Clone, Copy, Debug)]
struct ShockStates {
    left: [f64; 3],
    mid: [f64; 3],
    right: [f64; 3],
}

fn shock_states(mach: f64, eps: f64, rule: Internal) -> ShockStates {
    let rho_l = 1.0;
    let u_l = 1.0;
    let p_l = 1.0 / (GAMMA * mach * mach); // ⇒ a_L = 1/M₀, so u_L/a_L = M₀
    let rho_r = rh_density_ratio(mach);
    let p_r = p_l * rh_pressure_ratio(mach);
    let u_r = 1.0 / rho_r; // mass flux ρu = 1 across the shock

    let rho_m = eps * rho_l + (1.0 - eps) * rho_r;
    let mid = match rule {
        Internal::Hugoniot => {
            // Hugoniot curve through u_L in the (ρ, p) plane.
            let k = (GAMMA + 1.0) / (GAMMA - 1.0);
            let r = rho_m / rho_l;
            let p_m = p_l * (k * r - 1.0) / (k - r);
            // Mass + momentum give the mass flux m through this state. It is
            // NOT 1 for ε > 0 — see the module docs.
            let dv = 1.0 / rho_l - 1.0 / rho_m;
            let u_m = if dv.abs() > 1e-14 {
                ((p_m - p_l) / dv).max(0.0).sqrt() / rho_m
            } else {
                u_l
            };
            [rho_m, u_m, p_m]
        }
        Internal::Primitive => [
            rho_m,
            eps * u_l + (1.0 - eps) * u_r,
            eps * p_l + (1.0 - eps) * p_r,
        ],
    };
    ShockStates { left: [rho_l, u_l, p_l], mid, right: [rho_r, u_r, p_r] }
}

fn to_cons(eos: &IdealGas, s: [f64; 3]) -> ConsVar {
    let [rho, u, p] = s;
    eos.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, p / (rho * R_GAS)))
}

// ─── Scheme selection ────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Flux {
    Hllc,
    Rusanov,
}
impl Flux {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "hllc" => Some(Flux::Hllc),
            "rusanov" => Some(Flux::Rusanov),
            _ => None,
        }
    }
    fn label(self) -> &'static str {
        match self {
            Flux::Hllc => "hllc",
            Flux::Rusanov => "rusanov",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Limiter {
    /// First order in space: no reconstruction at all, as in the paper.
    None,
    Minmod,
    MonotonizedCentral,
}
impl Limiter {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "none" => Some(Limiter::None),
            "minmod" => Some(Limiter::Minmod),
            "mc" => Some(Limiter::MonotonizedCentral),
            _ => None,
        }
    }
    fn label(self) -> &'static str {
        match self {
            Limiter::None => "none",
            Limiter::Minmod => "minmod",
            Limiter::MonotonizedCentral => "mc",
        }
    }
    fn slope(self) -> Option<SlopeLimiter> {
        match self {
            Limiter::None => None,
            Limiter::Minmod => Some(SlopeLimiter::Minmod),
            Limiter::MonotonizedCentral => Some(SlopeLimiter::MonotonizedCentral),
        }
    }
}

/// Paper Table 1: CFL as a function of freestream Mach number.
fn cfl_for(mach: f64) -> f64 {
    if mach <= 6.0 + 1e-9 {
        0.5
    } else if mach <= 10.0 + 1e-9 {
        0.2
    } else {
        0.1
    }
}

// ─── One run ─────────────────────────────────────────────────────────────────

#[derive(Debug)]
struct Outcome {
    steps_done: u64,
    res0: f64,
    res_tail: f64,
    res_orders: f64,
    stable: bool,
    pert_early: f64,
    pert_max: f64,
    pert_final: f64,
    drift_cells: f64,
    rho_out_ratio: f64,
    nonphysical: bool,
    stop_reason: &'static str,
    secs: f64,
}

#[allow(clippy::too_many_arguments)]
fn run_case(
    mach: f64,
    eps: f64,
    flux: Flux,
    limiter: Limiter,
    internal: Internal,
    steps: u64,
    resid_every: u64,
    max_seconds: f64,
    recon: ReconstructionConfig,
) -> Outcome {
    let eos = IdealGas::air();
    let st = shock_states(mach, eps, internal);
    let (c_l, c_m, c_r) =
        (to_cons(&eos, st.left), to_cons(&eos, st.mid), to_cons(&eos, st.right));
    let rho_l = st.left[0];
    let rho_r = st.right[0];

    // 50 unit cells, x ∈ [0, 50]; cell i centred at i + ½. The shock's internal
    // state occupies cell I_SHOCK, so the discontinuity sits at x = 12 + ε.
    let mesh_cfg = UniformMeshConfig {
        nx: NCELL,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [NCELL as f64, 1.0, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let init = move |x: Vec3| {
        if x[0] < I_SHOCK as f64 {
            c_l
        } else if x[0] < (I_SHOCK + 1) as f64 {
            c_m
        } else {
            c_r
        }
    };

    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, FixedState(c_l))
        .with(BoundarySide::XHi, FixedMassFluxOutflow { rho_u: 1.0 })
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let cfl = cfl_for(mach);
    let cfg = SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs));
    match (flux, limiter.slope()) {
        (Flux::Hllc, None) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        (Flux::Rusanov, None) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        (Flux::Hllc, Some(sl)) => {
            let muscl = MusclPlugin::<UniformMesh>::hllc();
            app.add_plugins(muscl.with_limiter(sl).with_reconstruction(recon));
        }
        (Flux::Rusanov, Some(sl)) => {
            let muscl = MusclPlugin::<UniformMesh>::rusanov();
            app.add_plugins(muscl.with_limiter(sl).with_reconstruction(recon));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(cfg));
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    // ── March ───────────────────────────────────────────────────────────────
    let rho_of = |app: &App| -> Vec<f64> {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().expect("CfdState");
        (0..NCELL).map(|i| state.u[mesh.idx(i, 0, 0)].rho).collect()
    };
    let pert_of = |rho: &[f64]| -> f64 {
        (I_POST_LO..NCELL)
            .map(|i| ((rho[i] - rho_r) / rho_r).abs())
            .fold(0.0f64, f64::max)
    };

    let mut rho_prev = rho_of(&app);
    let mut resid: Vec<f64> = Vec::new();
    let mut pert_hist: Vec<(u64, f64)> = Vec::new();
    let mut pert_max = 0.0f64;
    let mut nonphysical = false;
    let mut steps_done = 0u64;
    let mut stop_reason = "steps_complete";
    let t0 = Instant::now();
    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= steps {
            break;
        }
        if max_seconds > 0.0 && t0.elapsed().as_secs_f64() >= max_seconds {
            stop_reason = "wall_clock";
            break;
        }
        app.run();
        let now = app.get_resource_ref::<SolverState>().unwrap().step;
        if now == step {
            continue; // mid-RK substep
        }
        steps_done = now;
        if !now.is_multiple_of(resid_every) && now != steps {
            continue;
        }
        let cur = rho_of(&app);
        // Non-physical check on the full state, not just density.
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().expect("CfdState");
            for i in 0..NCELL {
                let u = &state.u[mesh.idx(i, 0, 0)];
                if !u.rho.is_finite() || u.rho <= 0.0 || !u.rho_e.is_finite() {
                    nonphysical = true;
                    break;
                }
                let p = eos.pressure(u);
                if !p.is_finite() || p <= 0.0 {
                    nonphysical = true;
                    break;
                }
            }
        }
        let mut s = 0.0;
        for (a, b) in cur.iter().zip(rho_prev.iter()) {
            s += (a - b) * (a - b);
        }
        resid.push((s / NCELL as f64).sqrt());
        let p = pert_of(&cur);
        pert_max = pert_max.max(p);
        pert_hist.push((now, p));
        rho_prev = cur;
        nonphysical |= field_efvm_solver::unusable_state(&app).is_some();
        if nonphysical {
            stop_reason = "nonphysical";
            break;
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    nonphysical |= field_efvm_solver::unusable_state(&app).is_some();

    // ── Reduce ──────────────────────────────────────────────────────────────
    let res0 = resid.first().copied().unwrap_or(f64::NAN);
    // Tail = max over the final 10 % of samples (at least one), so a case that
    // converges then destabilises is not scored on a lucky final sample.
    let tail_lo = resid.len().saturating_sub((resid.len() / 10).max(1));
    let res_tail = resid[tail_lo..].iter().copied().fold(0.0f64, f64::max);
    let res_orders = if res0 > 0.0 && res_tail > 0.0 {
        (res0 / res_tail).log10()
    } else if res0 > 0.0 {
        f64::INFINITY // residual hit exact zero
    } else {
        f64::NAN
    };
    let stable = !nonphysical && res_orders >= 3.0 && stop_reason == "steps_complete";

    // Post-shock perturbation: "early" is the first sample at or past 1 % of the
    // run, so the growth factor is measured from a non-zero reference.
    let early_at = (steps / 100).max(resid_every);
    let pert_early = pert_hist
        .iter()
        .find(|(n, _)| *n >= early_at)
        .map(|(_, p)| *p)
        .or_else(|| pert_hist.first().map(|(_, p)| *p))
        .unwrap_or(f64::NAN);
    let pert_final = pert_hist.last().map(|(_, p)| *p).unwrap_or(f64::NAN);

    // Where is the shock now?
    let rho_final = rho_prev;
    let xs: Vec<f64> = (0..NCELL).map(|i| i as f64 + 0.5).collect();
    let trigger = rho_l + 0.5 * (rho_r - rho_l);
    let x_now = locate_front(
        Row::new(&xs, &rho_final, 1.0),
        &SearchWindow::unbounded(),
        &FrontRule::HalfJumpCrossing { trigger },
    )
    .map(|h| h.x);
    // The initial condition's half-jump crossing is cell I_SHOCK when
    // ρ_M ≥ trigger (ε small) and cell I_SHOCK+1 otherwise — compute it from the
    // same rule on the initial profile so drift is measured against like.
    let rho_init: Vec<f64> = (0..NCELL)
        .map(|i| {
            if i < I_SHOCK {
                rho_l
            } else if i == I_SHOCK {
                st.mid[0]
            } else {
                rho_r
            }
        })
        .collect();
    let x_init = locate_front(
        Row::new(&xs, &rho_init, 1.0),
        &SearchWindow::unbounded(),
        &FrontRule::HalfJumpCrossing { trigger },
    )
    .map(|h| h.x);
    let drift_cells = match (x_now, x_init) {
        (Some(a), Some(b)) => a - b,
        _ => f64::NAN,
    };
    let rho_out_ratio = rho_final[NCELL - 1] / rho_r;

    Outcome {
        steps_done,
        res0,
        res_tail,
        res_orders,
        stable,
        pert_early,
        pert_max,
        pert_final,
        drift_cells,
        rho_out_ratio,
        nonphysical,
        stop_reason,
        secs,
    }
}

// ─── Gates ───────────────────────────────────────────────────────────────────

/// Per-cell verdict. See the module docs for the provenance of each gate.
fn verdict(mach: f64, o: &Outcome) -> (bool, String) {
    let mut fails: Vec<String> = Vec::new();
    // K-A4
    if o.nonphysical {
        fails.push("K-A4 non-physical state".into());
    }
    if o.stop_reason == "wall_clock" {
        fails.push("K-A4 wall-clock cap hit (run incomplete)".into());
    }
    // K-A1: low Mach must converge.
    if mach < 2.0 && !o.stable {
        fails.push(format!(
            "K-A1 M0 < 2 must be STABLE (res_orders = {:.2} < 3)",
            o.res_orders
        ));
    }
    // K-A2: a converged case must still hold the shock where it started.
    if o.stable {
        if !(o.drift_cells.abs() <= 1.0) {
            fails.push(format!("K-A2 shock drift {:+.2} cells > 1", o.drift_cells));
        }
        if !((o.rho_out_ratio - 1.0).abs() <= 0.01) {
            fails.push(format!(
                "K-A2 outflow rho/rho_R = {:.4} outside 1 %",
                o.rho_out_ratio
            ));
        }
    }
    let pass = fails.is_empty();
    (pass, fails.join("; "))
}

// ─── CLI ─────────────────────────────────────────────────────────────────────

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    for w in args.windows(2) {
        if w[0] == name {
            return w[1].clone();
        }
    }
    for a in &args {
        if let Some(v) = a.strip_prefix(&format!("{name}=")) {
            return v.to_string();
        }
    }
    default.to_string()
}

fn list<T, F: Fn(&str) -> Option<T>>(s: &str, f: F, what: &str) -> Vec<T> {
    s.split(',')
        .map(|t| t.trim())
        .filter(|t| !t.is_empty())
        .map(|t| f(t).unwrap_or_else(|| panic!("cannot parse {what}: {t:?}")))
        .collect()
}

fn main() {
    let machs = list(&arg("--mach", "1.5,3,6,10,20"), |t| t.parse::<f64>().ok(), "--mach");
    let fluxes = list(&arg("--flux", "hllc,rusanov"), Flux::parse, "--flux");
    let limiters = list(&arg("--limiter", "none,minmod,mc"), Limiter::parse, "--limiter");
    let epss = list(
        &arg("--eps", "0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9"),
        |t| t.parse::<f64>().ok(),
        "--eps",
    );
    let internal = Internal::parse(&arg("--internal", "hugoniot"))
        .expect("--internal must be hugoniot | primitive");
    // Paper: steps × CFL = 20,000. `--cfl-time` scales that budget; 1.0 is the
    // paper's. Trimming it is recorded in the CSV and printed.
    let cfl_time: f64 = arg("--cfl-time", "20000").parse().expect("--cfl-time");
    let resid_every: u64 = arg("--resid-every", "100").parse().expect("--resid-every");
    let max_seconds: f64 = arg("--max-seconds", "120").parse().expect("--max-seconds");
    let csv_path = arg("--csv", "");

    println!("# Kitamura 1-D steady-shock stability test");
    println!("# reference: Kitamura, Roe & Ismail, AIAA J 47(1):44-53 (2009), doi:10.2514/1.33735, §III.A");
    println!("#            HLLC expectation via Kitamura, Computers & Fluids (2016) preprint, §3.1.1");
    println!("# grid = {NCELL} unit cells, shock internal state in cell {I_SHOCK} (0-based)");
    println!("# gamma = {GAMMA}, inviscid, SSP-RK3 in time, CFL from paper Table 1");
    println!("# internal-state rule = {}", internal.label());
    println!("# steps = {cfl_time} / CFL   (paper: steps x CFL = 20,000)");
    println!("# PASS BAND (fixed before running):");
    println!("#   K-A1  M0 < 2 must be STABLE (res_orders >= 3)");
    println!("#   K-A2  a STABLE cell must hold the shock: |drift| <= 1 cell, |rho_out/rho_R - 1| <= 0.01");
    println!("#   K-A4  no non-physical state, no wall-clock truncation");
    println!("# recorded, not gated: STABLE/UNSTABLE at M0 >= 3, res_orders, post-shock perturbation, drift");
    println!();

    let mut csv = String::from(
        "flux,limiter,internal,mach,eps,cfl,steps,steps_done,res0,res_tail,res_orders,\
         stable,pert_early,pert_max,pert_final,pert_growth,drift_cells,rho_out_ratio,\
         nonphysical,stop_reason,secs,pass,fail_reason\n",
    );
    let mut n_pass = 0usize;
    let mut n_fail = 0usize;
    let mut n_stable = 0usize;
    let mut n_total = 0usize;
    let t_all = Instant::now();

    for &flux in &fluxes {
        for &limiter in &limiters {
            println!(
                "## flux = {}   limiter = {}",
                flux.label(),
                limiter.label()
            );
            println!(
                "   {:>5}  {:>4}  {:>9}  {:>7}  {:>10}  {:>10}  {:>8}  {:>8}  {:>6}  verdict",
                "M0", "eps", "res_ord", "stable", "pert_fin", "pert_grow", "drift", "rho_out",
                "secs"
            );
            for &mach in &machs {
                for &eps in &epss {
                    let cfl = cfl_for(mach);
                    let steps = (cfl_time / cfl).round() as u64;
                    let o = run_case(
                        mach, eps, flux, limiter, internal, steps, resid_every, max_seconds,
                        ReconstructionConfig::default(),
                    );
                    let (pass, why) = verdict(mach, &o);
                    n_total += 1;
                    if pass {
                        n_pass += 1
                    } else {
                        n_fail += 1
                    }
                    if o.stable {
                        n_stable += 1
                    }
                    let growth = o.pert_final / o.pert_early;
                    println!(
                        "   {:>5}  {:>4.1}  {:>9.2}  {:>7}  {:>10.3e}  {:>10.2e}  {:>+8.2}  {:>8.4}  {:>6.1}  {}",
                        mach,
                        eps,
                        o.res_orders,
                        if o.stable { "yes" } else { "no" },
                        o.pert_final,
                        growth,
                        o.drift_cells,
                        o.rho_out_ratio,
                        o.secs,
                        if pass { "PASS".to_string() } else { format!("FAIL ({why})") }
                    );
                    let _ = writeln!(
                        csv,
                        "{},{},{},{},{},{},{},{},{:.6e},{:.6e},{:.4},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.4},{:.6},{},{},{:.2},{},{}",
                        flux.label(),
                        limiter.label(),
                        internal.label(),
                        mach,
                        eps,
                        cfl,
                        steps,
                        o.steps_done,
                        o.res0,
                        o.res_tail,
                        o.res_orders,
                        o.stable,
                        o.pert_early,
                        o.pert_max,
                        o.pert_final,
                        growth,
                        o.drift_cells,
                        o.rho_out_ratio,
                        o.nonphysical,
                        o.stop_reason,
                        o.secs,
                        pass,
                        why.replace(',', ";")
                    );
                }
            }
            println!();
        }
    }

    println!(
        "# matrix: {n_total} cells, {n_pass} PASS, {n_fail} FAIL, {n_stable} STABLE ({:.1} s total)",
        t_all.elapsed().as_secs_f64()
    );
    if !csv_path.is_empty() {
        if let Some(dir) = std::path::Path::new(&csv_path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        match std::fs::write(&csv_path, &csv) {
            Ok(()) => println!("# wrote {csv_path}"),
            Err(e) => eprintln!("# failed to write {csv_path}: {e}"),
        }
    }
    if n_fail > 0 {
        println!("RESULT: FAIL ({n_fail} of {n_total} matrix cells)");
        std::process::exit(1);
    }
    println!("RESULT: PASS (all {n_total} matrix cells)");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_blown_up_case_is_recorded_not_a_panic() {
        let (flux, limiter) = (Flux::Hllc, Limiter::MonotonizedCentral);
        // The default positivity clip would keep this case physical.
        let recon = ReconstructionConfig::unlimited();
        let o = run_case(20.0, 0.5, flux, limiter, Internal::Hugoniot, 40_000, 100, 0.0, recon);
        assert!(o.nonphysical && !o.stable);
        assert_eq!((o.stop_reason, o.steps_done), ("nonphysical", 100));
    }
}
