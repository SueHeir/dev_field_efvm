//! **Total-enthalpy preservation across a bow shock** — `H/H₀` along the
//! stagnation line of the inviscid hypersonic cylinder, at first and second
//! order.
//!
//! # The test, from the primary source
//!
//! Kitamura, Shima, Nakamura & Roe, *Evaluation of Euler Fluxes for Hypersonic
//! Heating Computations*, AIAA J. **48**(4):763–776 (2010),
//! `doi:10.2514/1.41605`, §III.B "Property 2: Conservation of Total Enthalpy".
//! Text read from the extracted PDF in the Chief-of-Staff literature drop
//! (`cfd_literature/nas_txt/[AIAA Journal 2010-apr vol. 48 iss. 4] …`).
//!
//! Why it matters, in the paper's words:
//!
//! > if a flux function is not designed to preserve total enthalpy `H`, the
//! > stagnation temperature `T₀`, and hence the calculated wall heat transfer
//! > rates `q_w`, may include significant errors. This aspect of the flux
//! > functions was already claimed by other researchers, but its importance has
//! > not yet been demonstrated in a quantitative sense.
//!
//! The paper's taxonomy puts the fluxes this tier ships in the **non-`H`-preserving**
//! camp. Its group 1 is "Godunov, Roe, van Leer" — fluxes whose energy equation
//! carries total *energy* `E`, with `H` reconstructed afterwards — against the
//! `H`-preserving groups 3 and 4 (Hänel, AUSMDV, AUSM⁺, AUSMPW⁺, RoeM) whose
//! energy flux is written `ṁ·H` directly (its Eq. 4):
//!
//! > We call these flux functions H-preserving fluxes (groups 3 and 4) in the
//! > rest of the paper, and this property is not accommodated in other popular
//! > fluxes (non-H-preserving fluxes, groups 1 and 2): for example, Godunov,
//! > Roe, and van Leer.
//!
//! HLLC and Rusanov are both of that kind: their fourth flux component is
//! `(ρe_t + p)·u_n` plus dissipation in the *conserved* variables, with no `H`
//! held fixed. (HLLE, in the paper's group 2, is the closest listed relative of
//! Rusanov; HLLC's closest listed relative is Roe, per Kitamura's 2016 preprint
//! quoted in `bench_carbuncle`.) So this case measures the error the paper says
//! we should have, and checks that it is the size the paper says, and that
//! second-order reconstruction shrinks it the way the paper says.
//!
//! ## The two quantitative claims being gated
//!
//! For the 2-D bow shock (its Fig. 6, a 48 × 120-cell cylinder from the 2009
//! companion paper):
//!
//! > the total enthalpy calculated by a non-H-preserving flux deviated at most
//! > 3% downstream the shock as well as inside the shock along `j = 60` cells
//! > […] These deviations are, however, greatly suppressed when second-order
//! > reconstruction is employed (Fig. 6c: note that the scale differs from
//! > Fig. 6b). This is because these errors are of the order of truncation […]
//! > although these fluxes still produce larger errors than H-preserving
//! > schemes.
//!
//! * **K-B1 — the first-order deviation is bounded.** `max |H/H₀ − 1|` over the
//!   fluid cells of the stagnation line, first order in space, must be
//!   **≤ 0.05**. The paper's figure is 3 %; the band here is 5 % because our
//!   mesh is *not* theirs — see "What this does not prove" below — and the
//!   measured value is always printed, so the margin is visible rather than
//!   hidden by a generous band. **This band was fixed before the first run.**
//! * **K-B2 — second order suppresses it.** `max |H/H₀ − 1|` with MUSCL
//!   reconstruction must be **strictly smaller** than the first-order value, for
//!   each limiter. The paper's claim is "greatly suppressed"; "greatly" is not a
//!   number, so the gate is the direction of the inequality and the ratio is
//!   reported. **PASS if `dev₂ < dev₁`.**
//!
//! Also reported, not gated: the deviation split into the shock band (within
//! `±2` cells of the captured front) and the region downstream of it, since the
//! paper distinguishes them; and the orders of density-residual reduction, for
//! the same reason `bench_carbuncle`'s cylinder gate reports rather than gates
//! it (a staircased ghost-cell IBM does not converge to machine zero).
//!
//! # Set-up
//!
//! Identical in geometry, non-dimensionalisation and boundary conditions to
//! `bench_carbuncle`'s `cylinder_carbuncle`, deliberately: that case is the
//! merged carbuncle gate this one extends, and sharing the set-up means the two
//! diagnostics are measured on the same flow. Perfect gas `γ = 1.4`, inviscid.
//! Cylinder of diameter `D = 1` at the origin, immersed in a Cartesian grid by
//! `field_efvm_ibm`'s sharp-interface ghost-cell IBM. Forebody only, `x ∈ [−1.25, 0]`.
//! Odd transverse cell count with half-cell-offset `y` bounds, so exactly one
//! cell row is centred on `y = 0`: that row is the stagnation line.
//!
//! Freestream `a∞ = 1`: `ρ∞ = 1`, `p∞ = 1/γ`, `u∞ = M∞`. Hence
//!
//! ```text
//! H₀ = (e_t + p/ρ)∞ = 1/(γ−1) + M∞²/2
//! ```
//!
//! which is exact in these units and is what `H/H₀` is normalised by — not a
//! value sampled from the inflow cell, so the diagnostic cannot be fooled by a
//! drifting freestream.
//!
//! # What this does not prove
//!
//! * **The mesh is not the paper's.** Kitamura's Fig. 6 is a 48 × 120 body-fitted
//!   grid; this is a uniform Cartesian grid with a staircased immersed boundary.
//!   The *shock* is captured in the interior in both cases, which is where the
//!   `H` error is generated, so the comparison is meaningful — but the near-wall
//!   cells differ completely, and the 3 % figure is therefore a guide to the
//!   order of magnitude rather than a number to match. That is why K-B1's band
//!   is 5 % and why K-B2, which is a self-comparison on *this* mesh, carries
//!   most of the test's weight.
//! * **There is no `H`-preserving flux in this tier to compare against.** The
//!   paper's sharpest statement — that `H`-preserving fluxes are flat across the
//!   shock where non-preserving ones oscillate — cannot be checked here until
//!   AUSM⁺-up lands (see `auto/cfd-efvm-ausm-plus-up-flux`). This case measures
//!   only the non-preserving branch of the comparison.
//! * **Inviscid.** The paper's point is about wall heat flux, which needs the
//!   viscous isothermal-wall path. That is part (c) of this goal and is
//!   WITHHELD; see the README.
//!
//! # Run
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_shock_position_enthalpy -- \
//!     --mach 6,10,20 --flux hllc,rusanov \
//!     --csv examples/bench_shock_position/out/enthalpy.csv
//! ```

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::fmt::Write as _;
use std::time::Instant;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058; // matches IdealGas::air()

// ─── Normal-shock relations, for the shock-front trigger ─────────────────────

/// Static pressure ratio across a normal shock at `M`.
fn normal_shock_p_ratio(m: f64) -> f64 {
    (2.0 * GAMMA * m * m - (GAMMA - 1.0)) / (GAMMA + 1.0)
}

// ─── Reconstruction selection ────────────────────────────────────────────────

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

/// Spatial order: `None` is first order (no reconstruction); the two limiters
/// are the second-order MUSCL path this tier ships.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Recon {
    First,
    Minmod,
    MonotonizedCentral,
}
impl Recon {
    fn label(self) -> &'static str {
        match self {
            Recon::First => "first_order",
            Recon::Minmod => "muscl_minmod",
            Recon::MonotonizedCentral => "muscl_mc",
        }
    }
    fn order(self) -> u32 {
        match self {
            Recon::First => 1,
            _ => 2,
        }
    }
    fn slope(self) -> Option<SlopeLimiter> {
        match self {
            Recon::First => None,
            Recon::Minmod => Some(SlopeLimiter::Minmod),
            Recon::MonotonizedCentral => Some(SlopeLimiter::MonotonizedCentral),
        }
    }
}

// ─── One run ─────────────────────────────────────────────────────────────────

#[derive(Debug)]
struct Outcome {
    steps_done: u64,
    dev_all: f64,
    dev_shock: f64,
    dev_down: f64,
    i_front: Option<usize>,
    n_fluid: usize,
    res_orders: f64,
    nonphysical: bool,
    stop_reason: &'static str,
    secs: f64,
    /// `(x, H/H₀)` along the stagnation line, fluid cells only.
    profile: Vec<(f64, f64)>,
}

#[allow(clippy::too_many_arguments)]
fn run_case(
    mach: f64,
    flux: Flux,
    recon: Recon,
    cells_per_d: usize,
    steps: u64,
    cfl: f64,
    resid_every: u64,
    max_seconds: f64,
) -> Outcome {
    // ── Geometry, matching bench_carbuncle/cylinder_carbuncle exactly ───────
    let d = 1.0_f64;
    let radius = 0.5 * d;
    let dx = d / cells_per_d as f64;
    let x_lo = -1.25;
    let x_hi = 0.0; // forebody only
    let nx = ((x_hi - x_lo) / dx).round() as usize;
    let ny = 2 * cells_per_d + 1; // odd ⇒ one row exactly on y = 0
    let y_half = 1.0 + 0.5 * dx;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [x_lo, -y_half, 0.0],
        bounds_hi: [x_hi, y_half, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // ── Freestream (a∞ = 1) ─────────────────────────────────────────────────
    let rho_inf = 1.0;
    let p_inf = 1.0 / GAMMA;
    let a_inf = (GAMMA * p_inf / rho_inf).sqrt(); // = 1
    let u_inf = mach * a_inf;
    let eos = IdealGas::air();
    let freestream = eos.prim_to_cons(&PrimVar::new(
        rho_inf,
        u_inf,
        0.0,
        0.0,
        p_inf,
        p_inf / (rho_inf * R_GAS),
    ));
    let init = move |_x: Vec3| freestream;
    // Exact freestream total enthalpy in these units.
    let h0 = 1.0 / (GAMMA - 1.0) + 0.5 * mach * mach;
    let p_trigger = p_inf + 0.5 * (p_inf * normal_shock_p_ratio(mach) - p_inf);

    let cfg = SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    };

    let cyl = Cylinder { center_xy: [0.0, 0.0], radius };
    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: p_inf },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall); // 2-D span

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        // Plugin order is load-bearing: the IBM ghost mirror and the MUSCL slope
        // pass both land in `MeshScheduleSet::PreFlux` with no declared order
        // between them, so the IBM plugins are registered FIRST to make the
        // slopes see this substep's mirrored solid-cell states. Registering the
        // flux plugin first reconstructs across a stale solid/fluid jump and goes
        // non-physical within ~50 steps at M ≥ 10. Documented in
        // `bench_carbuncle/README.md`'s note on the MUSCL ordering hazard.
        // The flow is inviscid, so the wall lets the gas slip.
        .add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new().with_slip())
        .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
    match (flux, recon.slope()) {
        (Flux::Hllc, None) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        (Flux::Rusanov, None) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        (Flux::Hllc, Some(sl)) => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(sl));
        }
        (Flux::Rusanov, Some(sl)) => {
            app.add_plugins(MusclPlugin::<UniformMesh>::rusanov().with_limiter(sl));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(cfg));
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    // ── March, tracking the density residual ────────────────────────────────
    let mut rho_prev: Vec<f64> = Vec::new();
    let mut resid: Vec<f64> = Vec::new();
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
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().expect("CfdState");
        let mask = reg.get::<SolidMask>().expect("SolidMask");
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let [ni, nj, nk] = mesh.dims();
        let mut cur = Vec::with_capacity(ni * nj * nk);
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let u = &state.u[c];
                    if !mask.solid[c]
                        && (!u.rho.is_finite() || u.rho <= 0.0 || !u.rho_e.is_finite())
                    {
                        nonphysical = true;
                    }
                    cur.push(if mask.solid[c] { 0.0 } else { u.rho });
                }
            }
        }
        if rho_prev.len() == cur.len() {
            let mut s = 0.0;
            for (a, b) in cur.iter().zip(rho_prev.iter()) {
                s += (a - b) * (a - b);
            }
            resid.push((s / cur.len() as f64).sqrt());
        }
        rho_prev = cur;
        nonphysical |= field_efvm_solver::unusable_state(&app).is_some();
        if nonphysical {
            stop_reason = "nonphysical";
            break;
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    nonphysical |= field_efvm_solver::unusable_state(&app).is_some();

    // ── Diagnose the stagnation line ────────────────────────────────────────
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().expect("CfdState");
    let mask = reg.get::<SolidMask>().expect("SolidMask");
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, _] = mesh.dims();

    // The row whose centre is (within rounding) y = 0.
    let j_stag = (0..nj)
        .min_by(|&a, &b| {
            let ya = mesh.cell_centroid(mesh.idx(0, a, 0))[1].abs();
            let yb = mesh.cell_centroid(mesh.idx(0, b, 0))[1].abs();
            ya.partial_cmp(&yb).unwrap()
        })
        .expect("nonempty grid");

    // Fluid cells on that row, scanning from the inflow toward the wall. Stop at
    // the first solid cell: everything past it is inside the cylinder.
    let mut profile: Vec<(f64, f64)> = Vec::new();
    let mut i_front: Option<usize> = None;
    let mut devs: Vec<(usize, f64)> = Vec::new();
    for i in 0..ni {
        let c = mesh.idx(i, j_stag, 0);
        if mask.solid[c] {
            break;
        }
        let u = &state.u[c];
        let p = eos.pressure(u);
        let h = (u.rho_e + p) / u.rho;
        let x = mesh.cell_centroid(c)[0];
        profile.push((x, h / h0));
        devs.push((i, (h / h0 - 1.0).abs()));
        if i_front.is_none() && p >= p_trigger {
            i_front = Some(i);
        }
    }
    let n_fluid = devs.len();
    let dev_all = devs.iter().map(|&(_, d)| d).fold(0.0f64, f64::max);
    // Shock band: within ±2 cells of the captured front. Downstream: everything
    // past it, up to the last fluid cell. Upstream of the shock the state is
    // untouched freestream, which is why it is not reported separately.
    let (dev_shock, dev_down) = match i_front {
        Some(f) => {
            let lo = f.saturating_sub(2);
            let hi = f + 2;
            (
                devs.iter()
                    .filter(|&&(i, _)| i >= lo && i <= hi)
                    .map(|&(_, d)| d)
                    .fold(0.0f64, f64::max),
                devs.iter()
                    .filter(|&&(i, _)| i > hi)
                    .map(|&(_, d)| d)
                    .fold(0.0f64, f64::max),
            )
        }
        None => (f64::NAN, f64::NAN),
    };

    let res_orders = match (resid.first(), resid.len()) {
        (Some(&r0), n) if n > 0 && r0 > 0.0 => {
            let tail_lo = n.saturating_sub((n / 10).max(1));
            let tail = resid[tail_lo..].iter().copied().fold(0.0f64, f64::max);
            if tail > 0.0 {
                (r0 / tail).log10()
            } else {
                f64::INFINITY
            }
        }
        _ => f64::NAN,
    };

    Outcome {
        steps_done,
        dev_all,
        dev_shock,
        dev_down,
        i_front,
        n_fluid,
        res_orders,
        nonphysical,
        stop_reason,
        secs,
        profile,
    }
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
    let machs = list(&arg("--mach", "6,10,20"), |t| t.parse::<f64>().ok(), "--mach");
    let fluxes = list(&arg("--flux", "hllc,rusanov"), Flux::parse, "--flux");
    let cells_per_d: usize = arg("--cells-per-d", "40").parse().expect("--cells-per-d");
    let cfl: f64 = arg("--cfl", "0.5").parse().expect("--cfl");
    let steps: u64 = arg("--steps", &format!("{}", 6000 * cells_per_d / 20))
        .parse()
        .expect("--steps");
    let resid_every: u64 = arg("--resid-every", "50").parse().expect("--resid-every");
    let max_seconds: f64 = arg("--max-seconds", "900").parse().expect("--max-seconds");
    // Pass band — fixed in the module docs / README before the first run.
    let band_h1: f64 = arg("--band-h1", "0.05").parse().expect("--band-h1");
    let csv_path = arg("--csv", "");
    let profile_prefix = arg("--profile-prefix", "");

    const RECONS: [Recon; 3] = [Recon::First, Recon::Minmod, Recon::MonotonizedCentral];

    println!("# Total-enthalpy preservation across a bow shock (inviscid cylinder)");
    println!("# reference: Kitamura, Shima, Nakamura & Roe, AIAA J 48(4):763-776 (2010),");
    println!("#            doi:10.2514/1.41605, SS III.B 'Property 2: Conservation of Total Enthalpy'");
    println!("# gamma = {GAMMA}, inviscid, D = 1, forebody x in [-1.25, 0], cells/D = {cells_per_d}");
    println!("# H0 = 1/(gamma-1) + M^2/2 (exact in a_inf = 1 units)");
    println!("# steps = {steps} (SSP-RK3, CFL {cfl})");
    println!("# PASS BAND (fixed before running):");
    println!("#   K-B1  first order:  max |H/H0 - 1| over the stagnation line <= {band_h1}");
    println!("#   K-B2  second order: max |H/H0 - 1| strictly < the first-order value, each limiter");
    println!("# reported, not gated: shock-band vs downstream split, density-residual orders");
    println!();

    let mut csv = String::from(
        "flux,recon,order,mach,cells_per_d,steps,steps_done,n_fluid,i_front,\
         dev_all,dev_shock,dev_down,res_orders,nonphysical,stop_reason,secs\n",
    );
    let mut verdicts: Vec<(String, bool, String)> = Vec::new();
    let t_all = Instant::now();

    for &flux in &fluxes {
        for &mach in &machs {
            println!("## flux = {}   M_inf = {mach}", flux.label());
            println!(
                "   {:>14}  {:>5}  {:>10}  {:>10}  {:>10}  {:>8}  {:>7}  {:>6}",
                "recon", "order", "dev_all", "dev_shock", "dev_down", "res_ord", "front", "secs"
            );
            let mut dev1: Option<f64> = None;
            let mut bad_run = false;
            for &recon in &RECONS {
                let o = run_case(
                    mach,
                    flux,
                    recon,
                    cells_per_d,
                    steps,
                    cfl,
                    resid_every,
                    max_seconds,
                );
                println!(
                    "   {:>14}  {:>5}  {:>10.4e}  {:>10.4e}  {:>10.4e}  {:>8.2}  {:>7}  {:>6.1}",
                    recon.label(),
                    recon.order(),
                    o.dev_all,
                    o.dev_shock,
                    o.dev_down,
                    o.res_orders,
                    o.i_front.map(|i| i.to_string()).unwrap_or_else(|| "none".into()),
                    o.secs
                );
                let _ = writeln!(
                    csv,
                    "{},{},{},{},{},{},{},{},{},{:.6e},{:.6e},{:.6e},{:.4},{},{},{:.2}",
                    flux.label(),
                    recon.label(),
                    recon.order(),
                    mach,
                    cells_per_d,
                    steps,
                    o.steps_done,
                    o.n_fluid,
                    o.i_front.map(|i| i as i64).unwrap_or(-1),
                    o.dev_all,
                    o.dev_shock,
                    o.dev_down,
                    o.res_orders,
                    o.nonphysical,
                    o.stop_reason,
                    o.secs
                );
                if !profile_prefix.is_empty() {
                    let path = format!(
                        "{profile_prefix}H_{}_M{}_{}.csv",
                        flux.label(),
                        mach,
                        recon.label()
                    );
                    if let Some(dir) = std::path::Path::new(&path).parent() {
                        let _ = std::fs::create_dir_all(dir);
                    }
                    let mut s = String::from("x,H_over_H0\n");
                    for (x, h) in &o.profile {
                        let _ = writeln!(s, "{x:.6},{h:.9}");
                    }
                    let _ = std::fs::write(&path, s);
                }

                // Any run that did not complete cleanly invalidates both gates
                // for this (flux, M) column, rather than being scored on a
                // truncated or non-physical state.
                if o.nonphysical || o.stop_reason != "steps_complete" || o.i_front.is_none() {
                    bad_run = true;
                    verdicts.push((
                        format!("{} M{} {}", flux.label(), mach, recon.label()),
                        false,
                        format!(
                            "run did not complete cleanly (stop_reason = {}, nonphysical = {}, front = {:?})",
                            o.stop_reason, o.nonphysical, o.i_front
                        ),
                    ));
                    continue;
                }

                match recon {
                    Recon::First => {
                        dev1 = Some(o.dev_all);
                        let pass = o.dev_all <= band_h1;
                        verdicts.push((
                            format!("K-B1 {} M{}", flux.label(), mach),
                            pass,
                            format!("max |H/H0 - 1| = {:.4e} vs band {band_h1}", o.dev_all),
                        ));
                    }
                    _ => {
                        if bad_run {
                            continue;
                        }
                        match dev1 {
                            Some(d1) => {
                                let pass = o.dev_all < d1;
                                verdicts.push((
                                    format!("K-B2 {} M{} {}", flux.label(), mach, recon.label()),
                                    pass,
                                    format!(
                                        "dev2 = {:.4e} vs dev1 = {:.4e} (ratio {:.3})",
                                        o.dev_all,
                                        d1,
                                        o.dev_all / d1
                                    ),
                                ));
                            }
                            None => verdicts.push((
                                format!("K-B2 {} M{} {}", flux.label(), mach, recon.label()),
                                false,
                                "no usable first-order reference".into(),
                            )),
                        }
                    }
                }
            }
            println!();
        }
    }

    println!("# verdicts");
    let mut n_fail = 0usize;
    for (name, pass, why) in &verdicts {
        if !pass {
            n_fail += 1;
        }
        println!("   {:<34} {}  {why}", name, if *pass { "PASS" } else { "FAIL" });
    }
    println!("# {:.1} s total", t_all.elapsed().as_secs_f64());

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
        println!("RESULT: FAIL ({n_fail} of {} checks)", verdicts.len());
        std::process::exit(1);
    }
    println!("RESULT: PASS (all {} checks)", verdicts.len());
}
