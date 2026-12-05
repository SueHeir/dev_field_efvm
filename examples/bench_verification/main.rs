//! **Numerical-verification gates for the dev_field_efvm finite-volume core.**
//!
//! These are *verification* checks, not validation: they compare the solver
//! against properties the discretisation is supposed to satisfy **exactly** (up
//! to floating-point round-off), with no experiment and no external reference
//! solution. They are the floor that every accuracy claim in
//! [`VALIDATION.md`](../VALIDATION.md) stands on; the write-up with evidence
//! tier, pass band and weakness per entry is
//! [`examples/VERIFICATION.md`](../VERIFICATION.md).
//!
//! Three gates, each a subcommand:
//!
//! | subcommand | property | needs |
//! |---|---|---|
//! | `freestream-uniform` | a uniform flow oblique to the grid stays uniform for 1000 steps on the uniform FIELD mesh | — |
//! | `freestream-amr`     | the same, on a **p4est** forest carrying two 2:1 refinement jumps | `--features mpi_backend` + a p4est install |
//! | `conservation`       | mass / momentum / energy in a closed box drift at round-off for 1000 steps, HLLC + Rusanov + MUSCL | — (the periodic arm also runs under `mpirun`, with `--features mpi_uniform` or `mpi_backend`) |
//! | `vortex-ranks`       | the isentropic-vortex density error is independent of the MPI rank count | `--features mpi_backend`, launched under `mpirun` |
//!
//! Every gate writes a CSV of `gate,case,metric,value,band,status` rows into
//! `--out <dir>` (default `examples/bench_verification/results`) and exits
//! non-zero if any row is `FAIL`. `sweep.py` drives all four and regenerates the
//! committed plots.
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_verification -- freestream-uniform
//! cargo run --release -p dev_field_efvm --bin bench_verification -- conservation
//! P4EST_PREFIX=... cargo build --release -p dev_field_efvm --bin bench_verification --features mpi_backend
//! mpirun -np 1 target/release/bench_verification freestream-amr
//! mpirun -np 4 target/release/bench_verification vortex-ranks
//!
//! # the periodic conservation arm on a rank ladder; `mpi_uniform` is the same
//! # MPI backends without p4est, which a structured periodic box does not need
//! cargo build --release -p dev_field_efvm --bin bench_verification --features mpi_uniform
//! for k in 1 2 4 8; do mpirun -np $k target/release/bench_verification conservation; done
//! ```
//!
//! ## Why these three
//!
//! A finite-volume scheme on a closed mesh has two algebraic identities that hold
//! *independently of the physics*, and one software property that must hold
//! independently of the decomposition:
//!
//! 1. **Free-stream preservation.** For a spatially constant state `u₀` the
//!    numerical flux on every face is the exact physical flux `F(u₀)·n`, so the
//!    discrete divergence is `Σ_f F(u₀)·n_f A_f = F(u₀) · Σ_f n_f A_f = 0`
//!    because a closed cell surface has zero vector area. The residual must
//!    therefore be round-off, *including across a 2:1 refinement jump*, where the
//!    coarse side sees four sub-faces whose areas must telescope to the coarse
//!    face area. This is the single sharpest test of face geometry + flux scatter:
//!    a wrong area, a wrong normal sign, a missing sub-face or a limiter that
//!    manufactures a slope on constant data all show up immediately.
//! 2. **Discrete conservation.** Interior faces are scattered twice with opposite
//!    sign, so `Σ_c V_c du_c/dt` telescopes to the boundary flux alone. With
//!    slip walls the mass and energy wall fluxes are identically zero, so total
//!    mass and energy are invariants of the discrete system.
//! 3. **Rank-count invariance.** Partitioning is a software decision, not a
//!    physical one. The same problem at 1, 2 and 4 ranks must produce the same
//!    answer to round-off, or every MPI result in the repo is unmoored.
//!
//! Reference for (1) and (2) as the standard first verification steps of a
//! compressible FV code: Thomas & Lombard, *Geometric conservation law and its
//! application to flow computations on moving grids*, AIAA J. 17(10):1030–1037
//! (1979) — the geometric conservation law, i.e. free-stream preservation; and
//! LeVeque, *Finite Volume Methods for Hyperbolic Problems*, CUP (2002), §4.1
//! (the conservation form and its telescoping property). Neither is an
//! "independent reference solution" in the validation sense — the exact answer
//! here is known a priori to be *no change at all*, which is precisely what makes
//! these checks sharp.

#![allow(clippy::needless_range_loop)]

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use grass_app::prelude::*;

// ─── Declared pass bands ─────────────────────────────────────────────────────
//
// These are derived from a round-off model *before* any run, not fitted to the
// measurements. See VERIFICATION.md for the derivation; the short version:
//
//   per-step floating-point residual of a telescoping sum over N_f faces
//        ~ sqrt(N_f) · eps          (eps = 2.22e-16)
//   accumulated as a random walk over N_s steps
//        ~ sqrt(N_s) · sqrt(N_f) · eps
//
// For the largest case here (N_f ≈ 5.3e4 interior faces, N_s = 1000 steps
// × 3 RK substages) that is ~ sqrt(3000)·sqrt(5.3e4)·2.22e-16 ≈ 2.8e-12.
// Bands are set one decade above that bound, and nothing in this file widens
// them to make a case pass.

/// Max relative per-component drift of a uniform state after 1000 steps.
const BAND_FREESTREAM: f64 = 1e-12;
/// Max relative drift of a conserved total after 1000 steps.
const BAND_CONSERVATION: f64 = 1e-11;
/// Max relative disagreement between rank counts. Enforced by `sweep.py`, which
/// is the only place that sees more than one rank count at a time; it is
/// declared here and written into the vortex summary CSV so the binary stays the
/// single source of truth for the band.
#[cfg_attr(not(feature = "mpi_backend"), allow(dead_code))]
const BAND_RANK_INVARIANCE: f64 = 1e-12;

/// Steps every gate runs. 1000 is the figure the goal fixes; it is long enough
/// that a *linear* round-off leak of 1e-15 per step would reach 1e-12 and trip
/// the band, which is the point of running this long rather than 20 steps.
const STEPS: usize = 1000;

// ─── CSV result sink ─────────────────────────────────────────────────────────

/// Collects `gate,case,metric,value,band,status` rows and reports overall pass.
struct Results {
    gate: &'static str,
    rows: Vec<String>,
    failed: usize,
    checks: usize,
    /// Whether this process prints the table and writes the CSV. Under MPI every
    /// rank runs the identical check logic on identically reduced values — so
    /// every rank reaches the same verdict — but only rank 0 reports, or `np`
    /// copies of the table would interleave and `np` writers would race on one
    /// path.
    report: bool,
}

impl Results {
    fn new(gate: &'static str) -> Self {
        Self {
            gate,
            rows: Vec::new(),
            failed: 0,
            checks: 0,
            report: true,
        }
    }

    /// Same bookkeeping, no printing and no file: for the non-zero MPI ranks.
    fn quiet(gate: &'static str) -> Self {
        Self { report: false, ..Self::new(gate) }
    }

    /// A gated row: `value <= band` is the PASS condition.
    fn check(&mut self, case: &str, metric: &str, value: f64, band: f64) -> bool {
        let pass = value.is_finite() && value <= band;
        self.checks += 1;
        if !pass {
            self.failed += 1;
        }
        if self.report {
            println!(
                "  {:<34} {:<22} {:>12.4e}  <= {:>8.1e}   {}",
                case,
                metric,
                value,
                band,
                if pass { "PASS" } else { "FAIL" },
            );
        }
        self.rows.push(format!(
            "{},{},{},{:.17e},{:.17e},{}",
            self.gate,
            case,
            metric,
            value,
            band,
            if pass { "PASS" } else { "FAIL" }
        ));
        pass
    }

    /// An ungated row: recorded and printed, never a FAIL. Used for the
    /// diagnostics that are *not* conservation statements (wall momentum
    /// impulse, refinement-face counts, …) so they cannot silently become a
    /// gate nobody derived a band for.
    fn note(&mut self, case: &str, metric: &str, value: f64) {
        if self.report {
            println!(
                "  {:<34} {:<22} {:>12.4e}  (diagnostic)",
                case, metric, value
            );
        }
        self.rows.push(format!(
            "{},{},{},{:.17e},,DIAGNOSTIC",
            self.gate, case, metric, value
        ));
    }

    /// Fail the gate outright with no numeric band — used for non-vacuity
    /// preconditions ("this run really did straddle a refinement jump").
    fn require(&mut self, case: &str, metric: &str, ok: bool, detail: f64) {
        self.checks += 1;
        if !ok {
            self.failed += 1;
        }
        if self.report {
            println!(
                "  {:<34} {:<22} {:>12.4e}  precondition  {}",
                case,
                metric,
                detail,
                if ok { "PASS" } else { "FAIL" }
            );
        }
        self.rows.push(format!(
            "{},{},{},{:.17e},,{}",
            self.gate,
            case,
            metric,
            detail,
            if ok { "PASS" } else { "FAIL" }
        ));
    }

    fn finish(self, out: &std::path::Path) -> bool {
        let stem = self.gate;
        self.finish_named(out, stem)
    }

    /// `finish` with the CSV file stem chosen by the caller, so a gate that runs
    /// at several rank counts can keep one file per count instead of having the
    /// last run clobber the others.
    fn finish_named(self, out: &std::path::Path, stem: &str) -> bool {
        if !self.report {
            return self.failed == 0;
        }
        std::fs::create_dir_all(out).expect("create results dir");
        let path = out.join(format!("{}.csv", stem));
        let mut text = String::from("gate,case,metric,value,band,status\n");
        for r in &self.rows {
            text.push_str(r);
            text.push('\n');
        }
        std::fs::write(&path, text).expect("write results csv");
        println!(
            "\n{}: {}/{} checks passed  -> {}",
            self.gate,
            self.checks - self.failed,
            self.checks,
            if self.failed == 0 { "PASS" } else { "FAIL" }
        );
        println!("wrote {}", path.display());
        self.failed == 0
    }
}

// ─── MPI world and whole-domain reductions ───────────────────────────────────
//
// `grass_mpi` is an *optional* dependency of this crate, pulled in by either
// `mpi_backend` (which also pulls p4est) or `mpi_uniform` (the same MPI backends
// without p4est — all a structured periodic box needs). In the plain serial build
// the crate is not in the dependency graph at all and cannot be named, so each
// helper below has a feature-free twin that is the identity. That twin is correct
// rather than merely convenient: with no MPI feature there is exactly one process,
// `UniformMeshPlugin` never decomposes the mesh, and a sum over owned cells on
// this rank *is* the sum over the whole domain.

/// `Some((rank, size))` in a build that has an MPI backend, `None` in the plain
/// serial build. `None` and `Some((0, 1))` are deliberately distinguishable: the
/// first names its result CSV `conservation.csv` (what `sweep.py` has always
/// read), the second `conservation_np1.csv`, so a rank ladder keeps one file per
/// rank count.
#[cfg(not(any(feature = "mpi_backend", feature = "mpi_uniform")))]
fn mpi_world() -> Option<(usize, usize)> {
    None
}

#[cfg(any(feature = "mpi_backend", feature = "mpi_uniform"))]
fn mpi_world() -> Option<(usize, usize)> {
    Some((
        grass_mpi::world_rank() as usize,
        grass_mpi::world_size() as usize,
    ))
}

#[cfg(not(any(feature = "mpi_backend", feature = "mpi_uniform")))]
fn global_sum(_app: &App, local: f64) -> f64 {
    local
}

#[cfg(any(feature = "mpi_backend", feature = "mpi_uniform"))]
fn global_sum(app: &App, local: f64) -> f64 {
    let comm = app
        .get_resource_ref::<grass_mpi::CommResource>()
        .expect("CommResource");
    comm.0.all_reduce_sum_f64(local)
}

#[cfg(not(any(feature = "mpi_backend", feature = "mpi_uniform")))]
fn global_min(_app: &App, local: f64) -> f64 {
    local
}

#[cfg(any(feature = "mpi_backend", feature = "mpi_uniform"))]
fn global_min(app: &App, local: f64) -> f64 {
    let comm = app
        .get_resource_ref::<grass_mpi::CommResource>()
        .expect("CommResource");
    comm.0.all_reduce_min_f64(local)
}

/// `max` through `-min(-x)`: the backend exposes sum and min only.
fn global_max(app: &App, local: f64) -> f64 {
    -global_min(app, -local)
}

/// Whole-domain `(mass, px, py, pz, energy)` from each rank's owned-cell sums.
///
/// Five separate reductions rather than one of five: the backend's contract is
/// scalar, and the cost is five messages once per probe, not per step.
fn global_totals5(app: &App, local: [f64; 5]) -> [f64; 5] {
    let mut g = [0.0f64; 5];
    for k in 0..5 {
        g[k] = global_sum(app, local[k]);
    }
    g
}

// ─── Shared problem setup ────────────────────────────────────────────────────

/// The oblique free-stream state. `(u, v, w)` is deliberately not aligned with
/// any mesh axis, face diagonal or body diagonal: the direction cosines are all
/// distinct and irrationally related, so every face of every cell sees a
/// genuinely oblique flux and no component can cancel by accident. Subsonic in
/// air (|U| ≈ 132 m/s, a ≈ 340 m/s) — free-stream preservation is a property of
/// the flux assembly, not of the Mach number.
fn freestream_prim() -> PrimVar {
    let rho = 1.225;
    let p = 101_325.0;
    PrimVar::new(rho, 103.0, 71.0, 37.0, p, p / (rho * 287.058))
}

/// A cubic-cell uniform mesh, `nx × ny × nz` with 2 ghost layers.
fn cubic_mesh(nx: usize, ny: usize, nz: usize, h: f64) -> UniformMeshConfig {
    UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * h, ny as f64 * h, nz as f64 * h],
        y_edges: None,
        z_edges: None,
    }
}

/// Which inviscid flux/reconstruction combination to assemble.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Scheme {
    Hllc,
    Rusanov,
    MusclMinmod,
    MusclMonotonizedCentral,
}

impl Scheme {
    fn name(self) -> &'static str {
        match self {
            Scheme::Hllc => "hllc",
            Scheme::Rusanov => "rusanov",
            Scheme::MusclMinmod => "muscl-hllc-minmod",
            Scheme::MusclMonotonizedCentral => "muscl-hllc-mc",
        }
    }
}

/// Assemble the inviscid Euler solver on a uniform mesh with the given scheme,
/// boundary registry and initial condition. `periodic` selects
/// `StructuredBoundaryPlugin` (which fills periodic ghost slabs) over the plain
/// `BoundaryPlugin`.
///
/// `halo` is which axes FIELD's **halo plan** wraps, and it is a different
/// question from which sides the boundary registry calls [`Periodic`]:
///
/// * `HaloPeriodicity::NONE` — the plan wraps nothing. A periodic axis is then
///   served by `periodic_wrap_system`'s rank-local copy of the opposite owned
///   slab, which is the global periodic neighbour only on an undecomposed mesh.
///   `cfd_boundary::validate_periodic_mesh` enforces exactly that.
/// * `HaloPeriodicity::ALL` — the plan owns every ghost band on every axis: a
///   cross-rank link where the process grid splits the axis, a self-owned local
///   copy where it does not. Accepted at any rank count, and the one the
///   periodic conservation arm uses so it can run decomposed.
///
/// The bundle is spelled out rather than taken from `FieldDefaultPlugins`
/// because that group has no way to pass a halo periodicity through; the three
/// plugins and their order are otherwise identical to it.
fn uniform_app(
    mesh: UniformMeshConfig,
    bcs: BoundaryRegistry,
    periodic: bool,
    halo: HaloPeriodicity,
    scheme: Scheme,
    cfl: f64,
    ic: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static,
) -> App {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(mesh).with_halo_periodicity(halo))
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin);
    if periodic {
        app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs));
    } else {
        app.add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    }
    match scheme {
        Scheme::Hllc => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Scheme::Rusanov => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        Scheme::MusclMinmod => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod));
        }
        Scheme::MusclMonotonizedCentral => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
            );
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();
    app
}

/// SSP-RK3 is three `app.run()` substeps per physical step.
const RK3_SUBSTEPS: usize = 3;

/// Advance `steps` full RK3 steps.
fn advance(app: &mut App, steps: usize) {
    for _ in 0..steps {
        for _ in 0..RK3_SUBSTEPS {
            app.run();
        }
    }
}

/// Assert the mesh was not decomposed, for the gates whose *measurement* is
/// rank-local.
///
/// This used to carry the reason "FIELD has no periodic rank-wrap exchange".
/// That was true when the gate was written and is false now: FIELD grew
/// [`HaloPeriodicity`], `UniformMesh::try_from_config_decomposed_periodic`
/// builds a decomposed periodic mesh, and `cfd_boundary::validate_periodic_mesh`
/// accepts a periodic axis at any rank count when the halo plan wraps it. The
/// periodic conservation arm now runs decomposed on the strength of that — see
/// [`gate_conservation`].
///
/// What is left is the honest reason, and it is about the *diagnostic*, not the
/// mesh: these gates reduce `max_rel_drift` nowhere, so on `np > 1` each rank
/// would report the worst drift over its own cells only and the gate would be
/// a weaker test wearing the same band. Probed through FIELD's halo plan rather
/// than the comm backend so this compiles identically in every feature build.
fn require_serial(app: &App, gate: &str) {
    let mesh = app
        .get_resource_ref::<UniformMesh>()
        .expect("UniformMesh resource");
    assert!(
        mesh.halo_plan().is_serial(),
        "gate `{gate}` is serial-only (its drift/impulse diagnostics are taken over \
         owned cells with no cross-rank reduction, so a decomposed run would gate \
         less than the band claims); the mesh came back decomposed"
    );
}

// ─── Gate 1a: free-stream preservation on the uniform FIELD mesh ─────────────

/// Max relative per-component deviation of every owned cell from `u0`.
///
/// Each component is normalised by its own magnitude in `u0`, which is why the
/// free-stream state has all three velocity components non-zero: a zero
/// reference would make the normalisation meaningless.
fn max_rel_drift<M: FvMesh>(mesh: &M, state: &CfdState, u0: &ConsVar) -> f64 {
    let scale = [
        u0.rho.abs(),
        u0.rho_u.abs(),
        u0.rho_v.abs(),
        u0.rho_w.abs(),
        u0.rho_e.abs(),
    ];
    let mut worst = 0.0f64;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = state.u[c];
        let d = [
            u.rho - u0.rho,
            u.rho_u - u0.rho_u,
            u.rho_v - u0.rho_v,
            u.rho_w - u0.rho_w,
            u.rho_e - u0.rho_e,
        ];
        for k in 0..5 {
            worst = worst.max(d[k].abs() / scale[k]);
        }
    }
    worst
}

fn gate_freestream_uniform(out: &std::path::Path) -> bool {
    let mut res = Results::new("freestream_uniform");
    println!("── Gate 1a: free-stream preservation, uniform FIELD mesh ──");
    println!(
        "   32x32x8 cubic cells, h = 1/32, oblique U = (103, 71, 37) m/s, \
         {STEPS} SSP-RK3 steps, CFL 0.4"
    );

    let eos = IdealGas::air();
    let u0 = eos.prim_to_cons(&freestream_prim());

    for &(scheme, bc_name) in &[
        (Scheme::Hllc, "periodic"),
        (Scheme::Rusanov, "periodic"),
        (Scheme::MusclMinmod, "periodic"),
        (Scheme::MusclMonotonizedCentral, "periodic"),
        (Scheme::Hllc, "transmissive"),
        (Scheme::MusclMinmod, "transmissive"),
    ] {
        let periodic = bc_name == "periodic";
        let bcs = if periodic {
            BoundaryRegistry::default()
                .with_axis(0, Periodic)
                .with_axis(1, Periodic)
                .with_axis(2, Periodic)
        } else {
            // All six sides zero-gradient: the ghost is a bit-copy of the owner,
            // so the boundary flux is also the exact physical flux.
            BoundaryRegistry::default()
        };
        let mesh = cubic_mesh(32, 32, 8, 1.0 / 32.0);
        // `HaloPeriodicity::NONE`: this gate is serial-only for its own reason
        // (see `require_serial`), so the rank-local wrap is exact and this is
        // bit-for-bit the mesh the gate has always run on.
        let mut app =
            uniform_app(mesh, bcs, periodic, HaloPeriodicity::NONE, scheme, 0.4, move |_x| u0);
        if periodic {
            require_serial(&app, "freestream-uniform");
        }
        advance(&mut app, STEPS);

        let drift = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            max_rel_drift(&*mesh, &state, &u0)
        };
        let steps_done = app.get_resource_ref::<SolverState>().unwrap().step;
        let final_t = app.get_resource_ref::<SolverState>().unwrap().time;
        let case = format!("{}/{}", scheme.name(), bc_name);
        res.require(
            &case,
            "steps_completed",
            steps_done as usize == STEPS,
            steps_done as f64,
        );
        res.note(&case, "final_time", final_t);
        res.check(&case, "max_rel_drift", drift, BAND_FREESTREAM);
    }

    res.finish(out)
}

// ─── Gate 2: discrete conservation in a closed box ───────────────────────────

/// Totals `(mass, px, py, pz, energy)` over owned cells.
fn totals<M: FvMesh>(mesh: &M, state: &CfdState) -> [f64; 5] {
    let mut t = [0.0f64; 5];
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let v = mesh.cell_volume(c);
        let u = state.u[c];
        t[0] += u.rho * v;
        t[1] += u.rho_u * v;
        t[2] += u.rho_v * v;
        t[3] += u.rho_w * v;
        t[4] += u.rho_e * v;
    }
    t
}

/// An **off-centre** pressure/density blob at rest. Off-centre on purpose: a
/// centred blob would make the net wall pressure impulse vanish by symmetry and
/// the momentum row would then be measuring the symmetry of the discretisation,
/// not conservation. Smooth (cosine taper) rather than a top-hat so MUSCL's
/// limiter is exercised on real gradients instead of being pinned at zero slope
/// everywhere.
fn blob_ic(eos: IdealGas, extent: [f64; 3]) -> impl Fn(Vec3) -> ConsVar + Send + Sync + 'static {
    move |x: Vec3| {
        // Fractions of the *actual* domain extent on each axis, so the blob sits
        // inside the box whatever aspect ratio the mesh has. (An earlier version
        // of this file hard-coded 0.5 * Lx for the z centre, which put the blob
        // outside a 32x32x8 box and made the whole gate vacuous — hence the
        // `dynamics_nonvacuous` precondition below.)
        let c = [0.37 * extent[0], 0.44 * extent[1], 0.5 * extent[2]];
        let r = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
        let r0 = 0.18 * extent[0];
        let s = if r < r0 {
            0.5 * (1.0 + (std::f64::consts::PI * r / r0).cos())
        } else {
            0.0
        };
        let rho = 1.225 * (1.0 + 2.0 * s);
        let p = 101_325.0 * (1.0 + 4.0 * s);
        eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, p / (rho * 287.058)))
    }
}

/// `(min, max, sum, count)` of density over this rank's owned cells.
///
/// Four reducible moments rather than `(min, max, mean)`: a mean cannot be
/// reduced across ranks without its count, and under MPI the spread has to be a
/// *whole-domain* spread. A rank whose subdomain happens to hold none of the blob
/// sees a spread of ~0 and would fail the `initial_rho_spread` precondition on a
/// perfectly healthy run.
fn rho_moments<M: FvMesh>(mesh: &M, state: &CfdState) -> (f64, f64, f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut sum = 0.0;
    let mut n = 0.0;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        lo = lo.min(state.u[c].rho);
        hi = hi.max(state.u[c].rho);
        sum += state.u[c].rho;
        n += 1.0;
    }
    (lo, hi, sum, n)
}

/// Reduce [`rho_moments`] to whole-domain `(min, max, spread)` where
/// `spread = (max - min) / mean`.
fn global_rho_spread(app: &App, local: (f64, f64, f64, f64)) -> (f64, f64, f64) {
    let lo = global_min(app, local.0);
    let hi = global_max(app, local.1);
    let sum = global_sum(app, local.2);
    let n = global_sum(app, local.3);
    (lo, hi, (hi - lo) / (sum / n))
}

/// This rank's halo receive-cell count — the non-vacuity probe for "the run
/// really exchanged something". Zero on one rank by construction.
fn halo_recv_cells<M: FvMesh>(mesh: &M) -> f64 {
    mesh.halo_plan()
        .links
        .iter()
        .map(|l| l.recv_cells.len())
        .sum::<usize>() as f64
}

fn gate_conservation(out: &std::path::Path) -> bool {
    // `None` in the plain serial build (no comm library in the graph at all),
    // `Some((rank, size))` under either MPI feature.
    let world = mpi_world();
    let (rank, size) = world.unwrap_or((0, 1));
    let mut res = if rank == 0 {
        Results::new("conservation")
    } else {
        Results::quiet("conservation")
    };
    if rank == 0 {
        println!("── Gate 2: discrete conservation in a closed box ──");
        println!(
            "   32x32x8 cubic cells, h = 1/32, off-centre smooth pressure blob (4x p, 3x rho), \
             {STEPS} SSP-RK3 steps, CFL 0.4"
        );
        println!(
            "   slip-wall box: mass + energy are gated (zero wall flux); momentum is a\n\
             \x20  DIAGNOSTIC because the walls exert a real pressure impulse. The periodic\n\
             \x20  box gates all five components, momentum included."
        );
        println!("   running on {size} rank(s)");
    }

    let eos = IdealGas::air();
    let h = 1.0 / 32.0;
    let extent = [32.0 * h, 32.0 * h, 8.0 * h];
    let n_global_cells = 32.0 * 32.0 * 8.0;
    let names = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy"];

    // Which boxes this process layout runs.
    //
    // The **periodic** box is the arm this gate can now run decomposed: its mesh
    // is built with `HaloPeriodicity::ALL`, so FIELD's halo plan owns every ghost
    // band on every axis — a cross-rank link where the process grid splits the
    // axis, a self-owned local copy where it does not — and
    // `cfd_boundary::validate_periodic_mesh` accepts that at any rank count. All
    // five totals are reduced over the whole domain before any band is applied.
    //
    // The **slip-wall** box keeps its `require_serial` guard and is skipped on
    // more than one rank. Nothing in FIELD stops it running decomposed; what is
    // missing is a derivation of what its wall-impulse momentum *diagnostic*
    // means per rank, and of how the six physical slab BCs interact with a
    // partition that cuts them. That is a separate question from the one this
    // gate's periodic arm answers, and widening it here would be a claim nobody
    // has measured.
    let box_kinds: &[&str] = if size == 1 {
        &["slipwall", "periodic"]
    } else {
        &["periodic"]
    };

    for &scheme in &[Scheme::Hllc, Scheme::Rusanov, Scheme::MusclMinmod] {
        for &box_kind in box_kinds {
            let periodic = box_kind == "periodic";
            let bcs = if periodic {
                BoundaryRegistry::default()
                    .with_axis(0, Periodic)
                    .with_axis(1, Periodic)
                    .with_axis(2, Periodic)
            } else {
                BoundaryRegistry::default()
                    .with_axis(0, SlipWall)
                    .with_axis(1, SlipWall)
                    .with_axis(2, SlipWall)
            };
            let halo = if periodic {
                HaloPeriodicity::ALL
            } else {
                HaloPeriodicity::NONE
            };
            let mesh = cubic_mesh(32, 32, 8, h);
            let mut app =
                uniform_app(mesh, bcs, periodic, halo, scheme, 0.4, blob_ic(eos, extent));
            if !periodic {
                require_serial(&app, "conservation");
            }

            // Mesh-side facts, read once after `prepare()` has decomposed.
            let (wraps_all, local_cells, local_halo) = {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let wrapped = mesh.halo_plan().periodicity();
                (
                    (0..3).all(|a| wrapped.axis(a)),
                    mesh.n_local_cells() as f64,
                    halo_recv_cells(&*mesh),
                )
            };
            let g_cells = global_sum(&app, local_cells);
            let g_halo = global_sum(&app, local_halo);

            let (local_q0, local_rho0) = {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.get::<CfdState>().unwrap();
                (totals(&*mesh, &state), rho_moments(&*mesh, &state))
            };
            let q0 = global_totals5(&app, local_q0);
            let (_, _, spread0) = global_rho_spread(&app, local_rho0);
            // Momentum starts at exactly zero (the blob is at rest), so it needs a
            // dimensional scale of its own: M0 * a0, the box mass times the
            // reference sound speed. Mass and energy normalise by themselves.
            let a0 = (1.4 * 101_325.0 / 1.225f64).sqrt();
            let scale = [q0[0], q0[0] * a0, q0[0] * a0, q0[0] * a0, q0[4]];

            advance(&mut app, STEPS);

            let (local_q1, local_rho1) = {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.get::<CfdState>().unwrap();
                (totals(&*mesh, &state), rho_moments(&*mesh, &state))
            };
            let q1 = global_totals5(&app, local_q1);
            let (min_rho, _, spread1) = global_rho_spread(&app, local_rho1);

            let case = format!("{}/{}", scheme.name(), box_kind);
            // A run that went non-physical conserves perfectly and means nothing.
            res.require(&case, "min_density_positive", min_rho > 0.0, min_rho);
            let steps_done = app.get_resource_ref::<SolverState>().unwrap().step;
            let final_t = app.get_resource_ref::<SolverState>().unwrap().time;
            res.require(
                &case,
                "steps_completed",
                steps_done as usize == STEPS,
                steps_done as f64,
            );
            // Non-vacuity, both ends: the blob must really be in the box at t=0,
            // and the field must still be meaningfully non-uniform at the end.
            res.require(&case, "initial_rho_spread", spread0 > 0.5, spread0);
            res.require(&case, "dynamics_nonvacuous", spread1 > 1e-3, spread1);
            res.note(&case, "final_time", final_t);
            res.note(&case, "ranks", size as f64);
            res.note(&case, "halo_recv_cells", g_halo);
            if periodic {
                // The decomposition preconditions. Without these three a
                // multi-rank "PASS" could mean the mesh silently came back
                // undecomposed, or that the wrap this arm depends on was not
                // actually requested, or that the ranks never exchanged a cell.
                res.require(
                    &case,
                    "halo_wraps_all_axes",
                    wraps_all,
                    if wraps_all { 1.0 } else { 0.0 },
                );
                res.require(
                    &case,
                    "cells_match_global_grid",
                    (g_cells - n_global_cells).abs() < 0.5,
                    g_cells,
                );
                res.require(
                    &case,
                    "halo_nonvacuous",
                    size == 1 || g_halo > 0.0,
                    g_halo,
                );
            }

            for k in 0..5 {
                let drift = (q1[k] - q0[k]).abs() / scale[k];
                let is_momentum = (1..=3).contains(&k);
                if is_momentum && !periodic {
                    res.note(&case, names[k], drift);
                } else {
                    res.check(&case, names[k], drift, BAND_CONSERVATION);
                }
            }
        }
    }

    // One CSV per rank count under MPI so a later run cannot clobber an earlier
    // one; the plain serial build keeps writing `conservation.csv`, which is the
    // name `sweep.py` has always read.
    match world {
        Some((_, size)) => res.finish_named(out, &format!("conservation_np{size}")),
        None => res.finish(out),
    }
}

// ─── Gate 2 negative control ─────────────────────────────────────────────────

/// Proves the conservation gate has teeth: inject a mass source of relative
/// strength `leak` per step and show the band is tripped. Run by `sweep.py`
/// with `leak = 1e-13`, which is ~100x smaller than the smallest physically
/// interesting leak and still two decades above the band after 1000 steps.
fn gate_conservation_negative_control(out: &std::path::Path, leak: f64) -> bool {
    let mut res = Results::new("conservation_negative_control");
    println!("── Gate 2 negative control: a {leak:.0e}/step mass leak must FAIL ──");

    let eos = IdealGas::air();
    let h = 1.0 / 32.0;
    let extent = [32.0 * h, 32.0 * h, 8.0 * h];
    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    let mesh = cubic_mesh(32, 32, 8, h);
    let mut app = uniform_app(
        mesh,
        bcs,
        false,
        HaloPeriodicity::NONE,
        Scheme::Hllc,
        0.4,
        blob_ic(eos, extent),
    );
    require_serial(&app, "conservation-negative-control");

    let q0 = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        totals(&*mesh, &state)
    };

    for _ in 0..STEPS {
        for _ in 0..RK3_SUBSTEPS {
            app.run();
        }
        // The leak: scale every cell's density by (1 + leak) once per step.
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.get_mut::<CfdState>().unwrap();
        for u in state.u.iter_mut() {
            u.rho *= 1.0 + leak;
        }
    }

    let q1 = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        totals(&*mesh, &state)
    };
    let drift = (q1[0] - q0[0]).abs() / q0[0];
    // Deliberately inverted logic: the *expected* outcome is that the band is
    // exceeded. `check` is reused so the CSV row format stays uniform; the
    // gate's own verdict is the negation.
    let band_tripped = !res.check("hllc/slipwall+leak", "mass", drift, BAND_CONSERVATION);
    println!(
        "  negative control: band {} -> control {}",
        if band_tripped {
            "tripped as required"
        } else {
            "NOT tripped"
        },
        if band_tripped { "PASS" } else { "FAIL" },
    );
    let _ = res.finish(out);
    band_tripped
}

// ─── Gate 1b + 3: p4est AMR and MPI rank-count invariance ────────────────────

#[cfg(not(feature = "mpi_backend"))]
fn gate_freestream_amr(_out: &std::path::Path) -> bool {
    eprintln!(
        "freestream-amr needs the p4est forest: rebuild with --features mpi_backend \
         (and a p4est install on P4EST_PREFIX)"
    );
    false
}

#[cfg(not(feature = "mpi_backend"))]
fn gate_vortex_ranks(_out: &std::path::Path) -> bool {
    eprintln!(
        "vortex-ranks needs real MPI ranks: rebuild with --features mpi_backend and \
         launch under `mpirun -np N`"
    );
    false
}

#[cfg(feature = "mpi_backend")]
use mpi_gates::{gate_freestream_amr, gate_vortex_ranks};

#[cfg(feature = "mpi_backend")]
mod mpi_gates {
    use super::*;
    use cfd_eos::EosResource;
    use cfd_solver::{
        cfl_generic_system, flux_system, halo_system, update_system, zero_rhs_system,
        RiemannFluxResource, Rk3Integrator, TimeIntegratorResource,
    };
    use field_core::{
        register_field_data, AdaptiveMesh, CommPlugin, FieldRegistryPlugin, MeshScheduleSet,
        StructuredMesh,
    };
    use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
    use grass_app::ScheduleSetupSet;
    use grass_mpi::CommResource;
    use grass_scheduler::Res;
    use std::sync::Arc;

    fn resize_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
        reg.resize_all(mesh.n_cells_total());
    }

    /// Hand-wired forest solver. FIELD ships no `ForestMeshPlugin`, so the
    /// systems are registered directly — the same wiring `examples/p4est_multirank`
    /// uses, kept deliberately identical so the two gates cannot diverge.
    fn forest_app(mesh: ForestMesh, bcs: BoundaryRegistry, rusanov: bool, cfl: f64) -> App {
        let eos = IdealGas::air();
        let mut app = App::new();
        app.add_plugins(CommPlugin);
        app.add_plugins(FieldRegistryPlugin);
        app.add_resource(mesh);
        app.add_resource(EosResource(Arc::new(eos)));
        if rusanov {
            app.add_resource(RiemannFluxResource(Arc::new(cfd_riemann::Rusanov)));
        } else {
            app.add_resource(RiemannFluxResource(Arc::new(cfd_riemann::Hllc)));
        }
        app.add_resource(TimeIntegratorResource(Arc::new(Rk3Integrator)));
        app.add_resource(SolverState::default());
        app.add_resource(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        });
        app.add_resource(bcs);
        register_field_data!(app, CfdState::default());

        app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
        app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
        app.add_update_system(
            cfd_boundary::boundary_system::<ForestMesh>,
            MeshScheduleSet::Boundary,
        );
        app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(flux_system::<ForestMesh>, MeshScheduleSet::Flux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
        app.prepare();
        app
    }

    fn all_reduce_sum(app: &App, local: f64) -> f64 {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        comm.0.all_reduce_sum_f64(local)
    }

    fn all_reduce_max(app: &App, local: f64) -> f64 {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        -comm.0.all_reduce_min_f64(-local)
    }

    /// 8x8x2 base trees over [0,1]x[0,1]x[0,0.25] — cubic cells, h = 1/8 at
    /// level 0.
    fn amr_layout() -> ForestLayout {
        ForestLayout {
            trees_x: 8,
            trees_y: 8,
            trees_z: 2,
            xmin: 0.0,
            xmax: 1.0,
            ymin: 0.0,
            ymax: 1.0,
            zmin: 0.0,
            zmax: 0.25,
            min_level: 0,
        }
    }

    /// Which refinement pattern to build on the base forest.
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Geometry {
        /// Two nested refinement slabs give **two** 2:1 jump planes: level 2 for
        /// x < 0.5, level 1 for 0.5 <= x < 0.75, level 0 beyond. Jump planes
        /// normal to x while the flow is oblique to x, so a sub-face area or
        /// normal-sign error cannot cancel against the free-stream direction.
        /// This is the headline geometry — a clean, localised refinement jump.
        Slab,
        /// A level-1 checkerboard of base cells: every refined cell is ringed by
        /// coarse face-neighbours, so coarse/fine interfaces blanket the domain
        /// and **any** space-filling-curve partition cut slices through some of
        /// them. Needed because p4est's SFC cut at np=2 does *not* cross the
        /// `Slab` jump planes (measured: zero cross-rank C/F faces), so the slab
        /// geometry alone cannot verify the cross-rank coarse/fine seam. Same
        /// trick `examples/p4est_multirank` uses, for the same reason.
        Checkerboard,
    }

    impl Geometry {
        fn name(self) -> &'static str {
            match self {
                Geometry::Slab => "slab-2jump",
                Geometry::Checkerboard => "checkerboard",
            }
        }
    }

    fn refined_forest(geom: Geometry) -> ForestMesh {
        let mut grid = ForestGrid::new(amr_layout()).expect("p4est forest");
        match geom {
            Geometry::Slab => {
                grid.refine(1, |cx, _cy, _cz, _h| cx < 0.75);
                grid.refine(2, |cx, _cy, _cz, _h| cx < 0.5);
            }
            Geometry::Checkerboard => {
                grid.refine(1, |cx, cy, _cz, h| {
                    // Level-0 cells only (edge 1/8 > 0.1), checkerboard by base
                    // (i+j) parity.
                    h > 0.1 && ((cx * 8.0).floor() as i64 + (cy * 8.0).floor() as i64) % 2 == 0
                });
            }
        }
        ForestMesh::new(grid)
    }

    pub fn gate_freestream_amr(out: &std::path::Path) -> bool {
        let mut res = Results::new("freestream_amr");
        let rank = grass_mpi::world_rank();
        let size = grass_mpi::world_size();
        if rank == 0 {
            println!("── Gate 1b: free-stream preservation, p4est AMR with refinement jumps ──");
            println!(
                "   8x8x2 base trees over [0,1]^2 x [0,0.25]; levels 2|1|0 in x, two 2:1 jump\n\
                 \x20  planes; oblique U = (103, 71, 37) m/s; {STEPS} SSP-RK3 steps, CFL 0.2"
            );
        }

        let eos = IdealGas::air();
        let u0 = eos.prim_to_cons(&freestream_prim());

        let mut all_ok = true;
        let mut total_xrank = 0.0f64;
        for &(geom, rusanov) in &[
            (Geometry::Slab, false),
            (Geometry::Slab, true),
            (Geometry::Checkerboard, false),
            (Geometry::Checkerboard, true),
        ] {
            let mesh = refined_forest(geom);
            // Non-vacuity, measured before stepping: how many coarse/fine faces
            // and how many cells at each level this partition actually holds.
            let (cf_faces, coarse, fine, n_local, xrank_cf) = {
                let mut n = 0usize;
                mesh.for_each_coarse_fine_face(&mut |_f| n += 1);
                let (coarse, fine) = mesh.level_counts();
                (
                    n,
                    coarse,
                    fine,
                    mesh.n_local_cells(),
                    mesh.cross_rank_refinement_faces(),
                )
            };

            let mut app = forest_app(mesh, BoundaryRegistry::default(), rusanov, 0.2);
            {
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut s = reg.get_mut::<CfdState>().unwrap();
                for u in s.u.iter_mut() {
                    *u = u0;
                }
            }
            advance(&mut app, STEPS);

            let local_drift = {
                let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.get::<CfdState>().unwrap();
                max_rel_drift(&*mesh, &state, &u0)
            };
            let drift = all_reduce_max(&app, local_drift);
            let g_cf = all_reduce_sum(&app, cf_faces as f64);
            let g_coarse = all_reduce_sum(&app, coarse as f64);
            let g_fine = all_reduce_sum(&app, fine as f64);
            let g_cells = all_reduce_sum(&app, n_local as f64);
            let g_xrank = all_reduce_sum(&app, xrank_cf as f64);
            let steps_done = app.get_resource_ref::<SolverState>().unwrap().step;
            let final_t = app.get_resource_ref::<SolverState>().unwrap().time;

            total_xrank += g_xrank;
            if rank == 0 {
                let case = format!(
                    "{}/{}",
                    if rusanov { "rusanov" } else { "hllc" },
                    geom.name()
                );
                res.note(&case, "cells_total", g_cells);
                res.note(&case, "level_min_cells", g_coarse);
                res.note(&case, "level_above_min_cells", g_fine);
                res.note(&case, "final_time", final_t);
                // Per-geometry, this is only ever a diagnostic: whether a given
                // SFC cut happens to cross a given jump is p4est's choice, not a
                // property of the solver. The gate-level precondition below is
                // what makes the multi-rank run non-vacuous.
                res.note(&case, "cross_rank_cf_faces", g_xrank);
                res.require(&case, "coarse_fine_faces", g_cf > 0.0, g_cf);
                res.require(
                    &case,
                    "steps_completed",
                    steps_done as usize == STEPS,
                    steps_done as f64,
                );
                res.check(&case, "max_rel_drift", drift, BAND_FREESTREAM);
            } else {
                all_ok &= drift <= BAND_FREESTREAM && g_cf > 0.0;
            }
        }

        if rank == 0 {
            // On more than one rank at least one of the four cases must have put
            // a coarse/fine interface across a partition boundary, or none of
            // them tested anything the single-rank run did not.
            res.require(
                "all-cases",
                "cross_rank_cf_faces_total",
                size == 1 || total_xrank > 0.0,
                total_xrank,
            );
        }

        if rank == 0 {
            let ok = res.finish(out);
            // One CSV per rank count so a later run cannot clobber an earlier one.
            let _ = std::fs::rename(
                out.join("freestream_amr.csv"),
                out.join(format!("freestream_amr_np{size}.csv")),
            );
            ok
        } else {
            all_ok
        }
    }

    // ── Gate 3: MPI rank-count invariance of the isentropic vortex ───────────

    /// The Shu isentropic vortex, nondimensional (rho_inf = p_inf = T_inf = 1),
    /// beta = 5, gamma = 1.4, advecting on a uniform mean flow. Same closed form
    /// as `examples/isentropic_vortex`, duplicated rather than shared because
    /// that example keeps it private to its TOML config struct.
    ///
    /// Shu, *Essentially Non-Oscillatory and Weighted Essentially
    /// Non-Oscillatory Schemes for Hyperbolic Conservation Laws*, ICASE Report
    /// 97-65 (1998), section 4.1.
    const V_GAMMA: f64 = 1.4;
    const V_BETA: f64 = 5.0;
    const V_DOMAIN: f64 = 10.0;
    const V_MEAN_U: f64 = 1.0;
    const V_MEAN_V: f64 = 0.7;
    /// Steps for the rank-invariance gate. Shorter than `STEPS` on purpose: the
    /// question here is whether the partition changes the answer, and 300 RK3
    /// steps already moves the vortex ~0.6 of its core radius across every
    /// internal partition seam at every decomposition used.
    const V_STEPS: usize = 300;

    fn vortex_state(t: f64, x: Vec3) -> ConsVar {
        let eos = IdealGas {
            gamma: V_GAMMA,
            r_gas: 1.0,
        };
        let cx = 0.5 * V_DOMAIN + V_MEAN_U * t;
        let cy = 0.5 * V_DOMAIN + V_MEAN_V * t;
        let dx = x[0] - cx;
        let dy = x[1] - cy;
        let r2 = dx * dx + dy * dy;
        let f = (0.5 * (1.0 - r2)).exp();
        let du = -V_BETA / (2.0 * std::f64::consts::PI) * dy * f;
        let dv = V_BETA / (2.0 * std::f64::consts::PI) * dx * f;
        let dtemp = -(V_GAMMA - 1.0) * V_BETA * V_BETA
            / (8.0 * V_GAMMA * std::f64::consts::PI.powi(2))
            * (1.0 - r2).exp();
        let temp = 1.0 + dtemp;
        let rho = temp.powf(1.0 / (V_GAMMA - 1.0));
        let p = rho.powf(V_GAMMA);
        eos.prim_to_cons(&PrimVar::new(
            rho,
            V_MEAN_U + du,
            V_MEAN_V + dv,
            0.0,
            p,
            temp,
        ))
    }

    pub fn gate_vortex_ranks(out: &std::path::Path) -> bool {
        let rank = grass_mpi::world_rank();
        let size = grass_mpi::world_size();
        let n = 64usize;
        let h = V_DOMAIN / n as f64;

        if rank == 0 {
            println!("── Gate 3: MPI rank-count invariance, isentropic vortex ──");
            println!(
                "   {n}x{n}x1 uniform FIELD mesh over [0,{V_DOMAIN}]^2, HLLC + SSP-RK3, CFL 0.4,\n\
                 \x20  {V_STEPS} steps, transmissive sides; running on {size} rank(s)"
            );
        }

        let mesh = UniformMeshConfig {
            nx: n,
            ny: n,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [V_DOMAIN, V_DOMAIN, h],
            y_edges: None,
            z_edges: None,
        };
        // Transmissive everywhere: the vortex perturbation is Gaussian-compact
        // and stays >= 4 core radii from every wall, so the boundary state is the
        // mean flow to ~1e-8 and zero-gradient faces inject nothing.
        //
        // This comment used to add "periodic is not usable here — FIELD has no
        // periodic rank-wrap exchange". That reason is gone: FIELD wraps on
        // request now (`HaloPeriodicity`), and the periodic conservation arm runs
        // decomposed on it. Periodic sides are still the wrong *problem* for this
        // gate — the Shu vortex is not periodic on [0,10]^2, so wrapping it would
        // re-enter the vortex's own tail and change the exact solution the L1
        // error is measured against — which is a physics reason, not a substrate
        // limitation.
        let bcs = BoundaryRegistry::default().with_axis(2, SlipWall);
        let mut app = uniform_app(
            mesh,
            bcs,
            false,
            HaloPeriodicity::NONE,
            Scheme::Hllc,
            0.4,
            |x| vortex_state(0.0, x),
        );

        let decomp_cells = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            mesh.n_local_cells() as f64
        };
        let halo_recv = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            mesh.halo_plan()
                .links
                .iter()
                .map(|l| l.recv_cells.len())
                .sum::<usize>() as f64
        };

        advance(&mut app, V_STEPS);

        // L1 density error against the exact translated vortex, volume-weighted
        // and globally reduced.
        let (local_num, local_den, rows) = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            let [ni, nj, nk] = mesh.dims();
            let mut num = 0.0;
            let mut den = 0.0;
            let mut rows = String::new();
            for k in 0..nk {
                for j in 0..nj {
                    for i in 0..ni {
                        let c = mesh.idx(i, j, k);
                        let xc = mesh.cell_centroid(c);
                        let exact = vortex_state(t, xc);
                        let v = mesh.cell_volume(c);
                        num += (state.u[c].rho - exact.rho).abs() * v;
                        den += v;
                        // Global integer index recovered from the centroid: the
                        // mesh is uniform with spacing h over [0, V_DOMAIN], so
                        // floor(x/h) is exact for every interior cell and is the
                        // same label on every rank count.
                        let gi = (xc[0] / h).floor() as i64;
                        let gj = (xc[1] / h).floor() as i64;
                        rows.push_str(&format!(
                            "{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
                            gi,
                            gj,
                            state.u[c].rho,
                            state.u[c].rho_u,
                            state.u[c].rho_v,
                            state.u[c].rho_w,
                            state.u[c].rho_e
                        ));
                    }
                }
            }
            (num, den, rows)
        };
        let l1 = all_reduce_sum(&app, local_num) / all_reduce_sum(&app, local_den);
        let g_cells = all_reduce_sum(&app, decomp_cells);
        let g_halo = all_reduce_sum(&app, halo_recv);
        let final_t = app.get_resource_ref::<SolverState>().unwrap().time;

        // Per-rank field dump; `sweep.py` merges and compares across rank counts.
        std::fs::create_dir_all(out).expect("create results dir");
        let path = out.join(format!("vortex_np{size}_rank{rank}.csv"));
        let mut text = String::from("gi,gj,rho,rho_u,rho_v,rho_w,rho_e\n");
        text.push_str(&rows);
        std::fs::write(&path, text).expect("write vortex field dump");

        if rank == 0 {
            let mut res = Results::new("vortex_ranks");
            let case = format!("np{size}");
            res.note(&case, "l1_density_error", l1);
            res.note(&case, "final_time", final_t);
            res.note(&case, "cells_total", g_cells);
            res.note(&case, "halo_recv_cells", g_halo);
            res.require(
                &case,
                "cells_match_global_grid",
                (g_cells - (n * n) as f64).abs() < 0.5,
                g_cells,
            );
            // A multi-rank run that exchanged no halo cells would make the whole
            // comparison vacuous.
            res.require(&case, "halo_nonvacuous", size == 1 || g_halo > 0.0, g_halo);
            // The cross-rank-count comparison itself lives in sweep.py, which is
            // the only place that sees all three runs. Write the summary row it
            // consumes.
            let summary = out.join(format!("vortex_summary_np{size}.csv"));
            std::fs::write(
                &summary,
                format!(
                    "ranks,l1_density_error,final_time,cells,halo_recv,band_rank_invariance\n\
                     {},{:.17e},{:.17e},{},{},{:.17e}\n",
                    size, l1, final_t, g_cells as u64, g_halo as u64, BAND_RANK_INVARIANCE
                ),
            )
            .expect("write vortex summary");
            println!("wrote {}", summary.display());
            let ok = res.finish(out);
            // Keep the per-rank-count gate CSVs distinct so one does not clobber
            // another.
            let _ = std::fs::rename(
                out.join("vortex_ranks.csv"),
                out.join(format!("vortex_ranks_np{size}.csv")),
            );
            ok
        } else {
            true
        }
    }
}

// ─── Entry point ─────────────────────────────────────────────────────────────

fn usage() -> ! {
    eprintln!(
        "usage: bench_verification <gate> [--out DIR]\n\
         gates:\n\
         \x20 freestream-uniform   uniform flow oblique to a uniform FIELD mesh, {STEPS} steps\n\
         \x20 freestream-amr       the same on a p4est forest with two 2:1 jumps (mpi_backend)\n\
         \x20 conservation         closed-box mass/momentum/energy, HLLC + Rusanov + MUSCL;\n\
         \x20                      the periodic arm also runs under `mpirun -np k` (mpi_uniform)\n\
         \x20 conservation-control negative control: an injected mass leak must FAIL the band\n\
         \x20 vortex-ranks         isentropic-vortex error vs rank count (mpi_backend, mpirun)"
    );
    std::process::exit(64);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        usage();
    }
    let gate = args[0].clone();
    let mut out = std::path::PathBuf::from("examples/bench_verification/results");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out = std::path::PathBuf::from(args.get(i).unwrap_or_else(|| usage()));
            }
            _ => usage(),
        }
        i += 1;
    }

    let ok = match gate.as_str() {
        "freestream-uniform" => gate_freestream_uniform(&out),
        "conservation" => gate_conservation(&out),
        "conservation-control" => gate_conservation_negative_control(&out, 1e-13),
        "freestream-amr" => gate_freestream_amr(&out),
        "vortex-ranks" => gate_vortex_ranks(&out),
        _ => usage(),
    };

    #[cfg(any(feature = "mpi_backend", feature = "mpi_uniform"))]
    grass_mpi::finalize_mpi();

    if !ok {
        std::process::exit(1);
    }
}
