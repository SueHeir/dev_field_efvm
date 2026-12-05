//! `bench_viscous_ranks` — is the **viscous operator** bitwise independent of the
//! MPI rank layout?
//!
//! # The defect this gate exists for
//!
//! `cfd_solver::assemble_viscous` builds the *tangential* columns of the face
//! velocity gradient from the mean of the two adjacent cells' centred gradients.
//! A ghost cell used to have no centred gradient of its own — forming one locally
//! needs its tangential neighbours, which are corner/edge ghosts, and FIELD's
//! halo moves only the six axis-face slabs — so a face with a ghost on either
//! side fell back to a **one-sided** tangential gradient.
//!
//! At a *physical* boundary that is decomposition-independent. At a *subdomain*
//! boundary it is not: the same face takes a two-sided average in a serial run,
//! so the tangential stress differed by `O(h)` between rank layouts, at every
//! subdomain boundary. `cfd_solver` now halo-exchanges the gradient tensor
//! (`ViscousGradients`) through those same six slabs, which closes it without a
//! 26-neighbour halo and without touching `field_core`.
//!
//! # The three gates
//!
//! | subcommand | property | tolerance |
//! |---|---|---|
//! | `viscous-rhs`     | the owned-cell viscous RHS is **bitwise** identical at 1, 2, 4, 8 ranks | exactly `0.0` |
//! | `viscous-rhs --no-grad-halo` | negative control: with the gradient exchange suppressed the same comparison must **FAIL** | `> 1e-6` |
//! | `evolved`         | the conserved state after 200 viscous SSP-RK3 steps agrees across rank counts | `1e-11` relative |
//!
//! Every tolerance above is declared in the constants below and written into the
//! summary CSVs, so `sweep.py` reads them back rather than choosing its own.
//! They were fixed **before** the first run: the first is zero because the fix
//! is an exact-arithmetic claim (both layouts visit the same faces in the same
//! axis order with the same operands, so there is no reassociation to absorb);
//! the third is *not* zero because the inviscid flux scatter accumulates a
//! cell's six face contributions in an order that depends on which faces are
//! local, and that reassociation is a property of `flux_system`, not of this
//! change (`examples/bench_verification` gate 3 carries the same `1e-12`-class
//! band for the same reason).
//!
//! # Build and run
//!
//! ```text
//! P4EST_PREFIX=... cargo build --release -p dev_field_efvm \
//!     --bin bench_viscous_ranks --features mpi_backend
//! mpirun -np 4 target/release/bench_viscous_ranks viscous-rhs
//! mpirun -np 4 target/release/bench_viscous_ranks viscous-rhs --no-grad-halo
//! mpirun -np 4 target/release/bench_viscous_ranks evolved
//! ```
//!
//! `sweep.py` drives the whole ladder (1, 2, 4, 8 ranks), performs the
//! cross-rank-count comparison — the only place that sees more than one rank
//! count — and regenerates the committed plots.
//!
//! # The flow, and why this one
//!
//! A 3-D Taylor–Green velocity field in a slip-wall box, `[0,1]³`:
//!
//! ```text
//!   u = ( U sin(kx) cos(ky) cos(kz),
//!        -U cos(kx) sin(ky) cos(kz),
//!         W sin(kx) sin(ky) sin(kz) ),   k = π,  W = U/4
//! ```
//!
//! Three properties earn it the job:
//!
//! * **Live mixed derivatives.** `∂u_x/∂y = -U k sin(kx) sin(ky) cos(kz)` varies
//!   with `x`, so the two cells either side of an `x`-face hold *different*
//!   tangential gradients and the two-sided average genuinely differs from the
//!   one-sided fallback. A field that varies along only one axis would hide the
//!   defect completely — the two cells' tangential gradients would be bit-equal
//!   and averaging one with the other would change nothing. The gate measures
//!   and reports that spread (`max_tangential_grad_jump`) so it cannot go
//!   vacuous unnoticed.
//! * **It is tangent to all six walls.** `u·n = 0` on every face of the box —
//!   `sin(kx) = 0` at `x = 0, 1`, likewise in `y` and, for `w`, in `z` — so plain
//!   slip walls are consistent with the flow and no boundary condition has to
//!   approximate anything. The `w` component is what makes a `z`-face seam carry
//!   a live tangential column (`∂w/∂x`, `∂w/∂y`) rather than only the `∇·u` term;
//!   it costs exact incompressibility, which a compressible gate does not need.
//! * **It decays viscously**, so the `evolved` gate is a real viscous run and
//!   not a steady state the operator could pass by returning zero.
//!
//! The mesh is `32³` cells over `[0,1]³`, which FIELD decomposes `[2,1,1]`,
//! `[2,2,1]` and `[2,2,2]` at 2, 4 and 8 ranks — so at 8 ranks all three axes
//! carry a subdomain seam, and every one of the three face orientations is
//! tested. All cell centres are at `(g + ½)/32`, exactly representable, so the
//! mesh arithmetic a decomposed run does is bit-identical to the serial one and
//! a *bitwise* claim is meaningful rather than lucky.
//!
//! # What this gate does not cover
//!
//! * **Uniform spacing only.** A mesh graded along a decomposed axis is not
//!   tested, and `field_core::UniformMesh` extrapolates its ghost coordinates
//!   from the *local* first-cell width — on a uniform grid with dyadic
//!   coordinates that reproduces the true neighbour centre exactly, but on a
//!   graded one it would not. That is a substrate property independent of this
//!   change; see the README.
//! * **No immersed boundary.** The solid mask is not exercised, so a solid cell
//!   straddling a subdomain seam is uncovered.
//! * **One node.** All ranks share one box; this is a decomposition-invariance
//!   check, not a scaling check.

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas, Viscosity};
use cfd_solver::{
    assemble_viscous, compute_viscous_gradients, CfdStatePlugin, FluxPlugin, IdealGasPlugin,
    IntegratorPlugin, SolverConfig, SolverPlugin, SolverState, ViscousGradients,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use std::sync::Arc;

// ─── Declared tolerances (fixed before the first run) ────────────────────────

/// Gate 1: the owned-cell viscous RHS must be **bitwise** identical between rank
/// counts. Zero, not a round-off band — see the module docs.
const BAND_VISCOUS_RHS: f64 = 0.0;
/// Gate 2 (negative control): with the gradient halo suppressed, the same
/// comparison must disagree by *more* than this, i.e. by a truncation-sized
/// amount rather than by round-off. Set from the serial emulation in
/// `cfd_solver::viscous_tests`, which measured 1.07e-2 at `h = 1`.
const BAND_NEGATIVE_CONTROL: f64 = 1e-6;
/// Gate 3: max relative per-component deviation of the conserved state after
/// [`EVOLVE_STEPS`] steps. Not zero: the inviscid flux scatter reassociates a
/// cell's face contributions when the rank layout changes. Bound estimate for
/// this case — `sqrt(3 · EVOLVE_STEPS) · sqrt(N_faces) · eps` with
/// `N_faces ≈ 1.0e5` — is `1.7e-12`; the band sits one decade above it.
const BAND_EVOLVED: f64 = 1e-11;

/// Cells per axis. `32³` over `[0,1]³` ⇒ `h = 1/32`, exactly representable.
const N: usize = 32;
/// Steps for gate 3. Long enough that the decaying field has moved well away
/// from the initial condition at every seam, short enough to run the whole
/// 1/2/4/8 ladder inside the sweep's budget.
const EVOLVE_STEPS: usize = 200;
/// SSP-RK3 is three scheduler passes per physical step.
const RK3_SUBSTEPS: usize = 3;

// ─── The flow ────────────────────────────────────────────────────────────────

/// Taylor–Green amplitude. Subsonic at the gas state below (`a ≈ 1.18`), so the
/// inviscid part of gate 3 stays smooth.
const U0: f64 = 0.1;
/// Out-of-plane amplitude — see [`taylor_green`].
const W0: f64 = 0.025;
/// Reference density and pressure (nondimensional).
const RHO0: f64 = 1.0;
const P0: f64 = 1.0;
/// `γ = 1.4`, `R = 1` ⇒ `T = p/ρ`.
const GAS: IdealGas = IdealGas { gamma: 1.4, r_gas: 1.0 };
/// Constant `μ`, not Sutherland: a `T`-dependent `μ` would mix the conduction
/// term into the stress and make a failure harder to attribute. `μ = 1e-3` with
/// `U = 0.1`, `L = 1` gives `Re = 100`, so the field decays visibly over
/// [`EVOLVE_STEPS`] without the viscous CFL dominating the step.
const MU: f64 = 1.0e-3;
const VISC: Viscosity = Viscosity::Constant(MU);

/// The initial state: 3-D Taylor–Green velocity plus its classical pressure.
fn taylor_green(x: Vec3) -> ConsVar {
    let k = std::f64::consts::PI;
    let (sx, cx) = ((k * x[0]).sin(), (k * x[0]).cos());
    let (sy, cy) = ((k * x[1]).sin(), (k * x[1]).cos());
    let (sz, cz) = ((k * x[2]).sin(), (k * x[2]).cos());
    let u = U0 * sx * cy * cz;
    let v = -U0 * cx * sy * cz;
    // A small out-of-plane component, zero on every wall (`sin(kz) = 0` at
    // `z = 0, 1`), so the slip walls stay exact. Its purpose is to put a *live*
    // tangential column into the `z`-face stress: with `w ≡ 0`, `∂w/∂x` and
    // `∂w/∂y` vanish identically and a `z`-seam would exercise the tangential
    // average only through `∇·u`. It costs exact incompressibility, which this
    // compressible gate does not need.
    let w = W0 * sx * sy * sz;
    let p = P0
        + RHO0 * U0 * U0 / 16.0
            * ((2.0 * k * x[0]).cos() + (2.0 * k * x[1]).cos())
            * ((2.0 * k * x[2]).cos() + 2.0);
    let t = p / (RHO0 * GAS.r_gas);
    GAS.prim_to_cons(&PrimVar::new(RHO0, u, v, w, p, t))
}

/// `32³` cells over the unit cube with 2 ghost layers. Every edge is `g/32` and
/// every centre `(g + ½)/32` — dyadic, hence exact.
fn unit_cube_mesh() -> UniformMeshConfig {
    UniformMeshConfig {
        nx: N,
        ny: N,
        nz: N,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 1.0],
        y_edges: None,
        z_edges: None,
    }
}

/// Global `(gi, gj, gk)` cell label from a centroid. `h = 1/32` and the centre
/// is `(g + ½) h`, so `x / h` is exactly `g + ½` and the floor is exactly `g` —
/// the same label on every rank count.
fn global_label(x: Vec3) -> (i64, i64, i64) {
    let h = 1.0 / N as f64;
    (
        (x[0] / h).floor() as i64,
        (x[1] / h).floor() as i64,
        (x[2] / h).floor() as i64,
    )
}

// ─── Result sink ─────────────────────────────────────────────────────────────

/// Collects `gate,case,metric,value,band,status` rows and reports overall pass.
/// Same shape as `examples/bench_verification` so one plotting convention covers
/// both.
struct Results {
    gate: &'static str,
    rows: Vec<String>,
    failed: usize,
    checks: usize,
}

impl Results {
    fn new(gate: &'static str) -> Self {
        Self { gate, rows: Vec::new(), failed: 0, checks: 0 }
    }

    /// Recorded and printed, never a FAIL — for diagnostics nobody derived a
    /// band for.
    fn note(&mut self, case: &str, metric: &str, value: f64) {
        println!("  {:<18} {:<28} {:>13.6e}  (diagnostic)", case, metric, value);
        self.rows
            .push(format!("{},{},{},{:.17e},,DIAGNOSTIC", self.gate, case, metric, value));
    }

    /// A precondition with no numeric band — "this run really did straddle a
    /// subdomain seam".
    fn require(&mut self, case: &str, metric: &str, ok: bool, detail: f64) {
        self.checks += 1;
        if !ok {
            self.failed += 1;
        }
        println!(
            "  {:<18} {:<28} {:>13.6e}  precondition  {}",
            case,
            metric,
            detail,
            if ok { "PASS" } else { "FAIL" }
        );
        self.rows.push(format!(
            "{},{},{},{:.17e},,{}",
            self.gate,
            case,
            metric,
            detail,
            if ok { "PASS" } else { "FAIL" }
        ));
    }

    fn finish(self, out: &std::path::Path, name: &str) -> bool {
        std::fs::create_dir_all(out).expect("create results dir");
        let path = out.join(format!("{name}.csv"));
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

/// This rank's id and the world size. The binary carries
/// `required-features = ["mpi_backend"]`, so `grass_mpi` is always the real
/// backend here — a gate that silently reported one rank would be worse than a
/// gate that refuses to build.
fn rank() -> i32 {
    grass_mpi::world_rank()
}

fn size() -> i32 {
    grass_mpi::world_size()
}

fn all_reduce_sum(app: &App, local: f64) -> f64 {
    let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
    comm.0.all_reduce_sum_f64(local)
}

fn all_reduce_max(app: &App, local: f64) -> f64 {
    let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
    -comm.0.all_reduce_min_f64(-local)
}

/// Halo ghost cells this rank receives, summed over its links.
fn halo_recv_cells(mesh: &UniformMesh) -> usize {
    mesh.halo_plan().links.iter().map(|l| l.recv_cells.len()).sum()
}

// ─── Gate 1 + 2: the viscous RHS itself ──────────────────────────────────────

/// Assemble **only** the viscous operator, once, on the analytic field, and dump
/// the owned-cell RHS keyed by global cell label.
///
/// Deliberately *not* a time-stepped run. The claim being gated is about
/// `assemble_viscous`'s arithmetic, and isolating it means the comparison cannot
/// be contaminated by the inviscid flux scatter's rank-dependent reassociation
/// (which gate 3 measures separately, with a band).
///
/// Every cell — interior *and* ghost — starts from the closed form, exactly as
/// `cfd_solver::viscous_tests` does, so no boundary condition enters the
/// measurement. The state halo still runs: at a subdomain seam it overwrites a
/// ghost with its owner's value, which is the same number, and running it keeps
/// the gate on the real code path.
fn gate_viscous_rhs(out: &std::path::Path, grad_halo: bool) -> bool {
    let (rank, size) = (rank(), size());
    let tag = if grad_halo { "withhalo" } else { "nohalo" };
    if rank == 0 {
        println!(
            "── Gate {}: viscous-RHS rank-count invariance{} ──",
            if grad_halo { "1" } else { "2 (negative control)" },
            if grad_halo { "" } else { ", gradient halo SUPPRESSED" }
        );
        println!(
            "   {N}³ uniform FIELD mesh over [0,1]³, 3-D Taylor–Green at Re = {:.0},\n\
             \x20  constant μ = {MU:e}; one viscous assembly from the closed form;\n\
             \x20  running on {size} rank(s); tolerance {}",
            RHO0 * U0 / MU,
            if grad_halo {
                format!("{BAND_VISCOUS_RHS:.1e} (bitwise)")
            } else {
                format!("must exceed {BAND_NEGATIVE_CONTROL:.1e}")
            }
        );
    }

    // Minimal app: mesh + registry + comm + state + gas. No flux plugin, no
    // integrator, no boundary plugin — nothing in this gate steps in time, and
    // the IC already fills the ghost layers analytically.
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: unit_cube_mesh() })
        .add_plugins(CfdStatePlugin::new(taylor_green))
        .add_plugins(IdealGasPlugin);
    // The gas plugin defaults to air; this case is nondimensional (R = 1), and
    // the initial condition is built from `GAS`, so both EOS resources are
    // replaced to match it. `add_resource` replaces by type.
    app.add_resource(GAS);
    app.add_resource(EosResource(Arc::new(GAS)));
    app.add_resource(VISC);
    app.prepare();

    let (dump, n_local, halo, ghost_grads, jump) = {
        let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
        let reg = app.get_resource_ref::<FieldRegistry>().expect("FieldRegistry");
        let comm = app.get_resource_ref::<CommResource>().expect("CommResource");

        // 1. the everyday state halo.
        field_core::halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);

        // 2. the gradient tensor, and (unless suppressed) its own exchange.
        let mut grads = ViscousGradients::default();
        {
            let state = reg.expect::<CfdState>("CfdState not registered");
            compute_viscous_gradients(&*mesh, &state.u, None, &mut grads);
        }
        let owned = grads.has_grad.iter().filter(|&&g| g).count();
        if grad_halo {
            field_core::halo_exchange_forward(mesh.halo_plan(), &mut grads, &*comm.0);
        }
        let ghost = grads.has_grad.iter().filter(|&&g| g).count() - owned;

        // How much the two sides of a subdomain-seam face actually disagree
        // about the tangential gradient. If this were zero the gate would be
        // vacuous: the one-sided fallback and the two-sided average would
        // coincide.
        let jump = tangential_grad_jump(&mesh, &grads);

        // 3. the operator.
        let mut dump = String::from("gi,gj,gk,rhs_rho,rhs_rho_u,rhs_rho_v,rhs_rho_w,rhs_rho_e\n");
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        state.rhs = vec![ConsVar::ZERO; mesh.n_cells_total()];
        assemble_viscous(&*mesh, &mut state, None, &GAS, &VISC, Some(&grads));
        let [ni, nj, nk] = mesh.dims();
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let (gi, gj, gk) = global_label(mesh.cell_centroid(c));
                    let r = state.rhs[c];
                    dump.push_str(&format!(
                        "{gi},{gj},{gk},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
                        r.rho, r.rho_u, r.rho_v, r.rho_w, r.rho_e
                    ));
                }
            }
        }
        (dump, mesh.n_local_cells() as f64, halo_recv_cells(&mesh) as f64, ghost, jump)
    };

    let g_cells = all_reduce_sum(&app, n_local);
    let g_halo_total = all_reduce_sum(&app, halo);
    let g_ghost_grads = all_reduce_sum(&app, ghost_grads as f64);
    let g_jump = all_reduce_max(&app, jump);

    std::fs::create_dir_all(out).expect("create results dir");
    std::fs::write(out.join(format!("vrhs_{tag}_np{size}_rank{rank}.csv")), dump)
        .expect("write viscous-RHS dump");

    if rank != 0 {
        return true;
    }

    let mut res = Results::new("viscous_rhs");
    let case = format!("np{size}");
    res.note(&case, "cells_total", g_cells);
    res.note(&case, "halo_recv_cells", g_halo_total);
    res.note(&case, "ghost_gradients_received", g_ghost_grads);
    res.note(&case, "max_tangential_grad_jump", g_jump);
    res.require(
        &case,
        "cells_match_global_grid",
        (g_cells - (N * N * N) as f64).abs() < 0.5,
        g_cells,
    );
    // A multi-rank run that exchanged nothing would make the comparison vacuous.
    res.require(&case, "halo_nonvacuous", size == 1 || g_halo_total > 0.0, g_halo_total);
    res.require(
        &case,
        "grad_halo_nonvacuous",
        size == 1 || !grad_halo || g_ghost_grads > 0.0,
        g_ghost_grads,
    );
    // The field really does hold different tangential gradients either side of a
    // seam face, so the one-sided fallback and the two-sided average differ.
    // Only meaningful once there *is* a seam and the gradients crossed it: a
    // serial run has no non-local faces, and the negative control deliberately
    // leaves the ghosts gradient-less.
    res.require(
        &case,
        "tangential_gradients_differ",
        size == 1 || !grad_halo || g_jump > 0.0,
        g_jump,
    );

    let summary = out.join(format!("vrhs_{tag}_summary_np{size}.csv"));
    std::fs::write(
        &summary,
        format!(
            "ranks,grad_halo,cells,halo_recv,ghost_grads,max_tangential_grad_jump,\
             band_viscous_rhs,band_negative_control\n\
             {},{},{},{},{},{:.17e},{:.17e},{:.17e}\n",
            size,
            grad_halo as u8,
            g_cells as u64,
            g_halo_total as u64,
            g_ghost_grads as u64,
            g_jump,
            BAND_VISCOUS_RHS,
            BAND_NEGATIVE_CONTROL,
        ),
    )
    .expect("write viscous-RHS summary");
    println!("wrote {}", summary.display());
    res.finish(out, &format!("viscous_rhs_{tag}_np{size}"))
}

/// The largest disagreement, over every face that has a **non-local** cell on
/// one side, between the two sides' centred tangential gradients.
///
/// This is the quantity the defect was about: zero means one-sided and two-sided
/// agree and the gate proves nothing; large means the two layouts really did have
/// something to differ about. Returns 0 on a serial run (no non-local faces).
fn tangential_grad_jump(mesh: &UniformMesh, grads: &ViscousGradients) -> f64 {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let mut worst = 0.0f64;
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let raw = [i + ng, j + ng, k + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                let Some(gc) = grads.tensor(c) else { continue };
                for axis in 0..3 {
                    for side in [-1i64, 1] {
                        let mut nb = raw;
                        nb[axis] = (nb[axis] as i64 + side) as usize;
                        let nc = mesh.idx_raw(nb[0], nb[1], nb[2]);
                        if mesh.is_local_cell(nc) {
                            continue; // not a subdomain seam face
                        }
                        let Some(gn) = grads.tensor(nc) else { continue };
                        for m in 0..3 {
                            for d in 0..3 {
                                if d == axis {
                                    continue; // normal column, not tangential
                                }
                                worst = worst.max((gc[m][d] - gn[m][d]).abs());
                            }
                        }
                    }
                }
            }
        }
    }
    worst
}

// ─── Gate 3: the evolved state ───────────────────────────────────────────────

/// Run the full viscous solver for [`EVOLVE_STEPS`] steps and dump the conserved
/// state, so the cross-rank comparison covers a real trajectory and not just one
/// operator evaluation.
fn gate_evolved(out: &std::path::Path) -> bool {
    let (rank, size) = (rank(), size());
    if rank == 0 {
        println!("── Gate 3: evolved-state rank-count invariance ──");
        println!(
            "   {N}³ uniform FIELD mesh over [0,1]³, 3-D Taylor–Green at Re = {:.0},\n\
             \x20  HLLC + viscous + SSP-RK3, CFL 0.4, {EVOLVE_STEPS} steps, slip walls;\n\
             \x20  running on {size} rank(s); band {BAND_EVOLVED:.1e} relative",
            RHO0 * U0 / MU
        );
    }

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: unit_cube_mesh() })
        .add_plugins(CfdStatePlugin::new(taylor_green))
        .add_plugins(IdealGasPlugin);
    // Nondimensional gas and a constant μ, replacing the gas plugin's air +
    // Sutherland defaults (`add_resource` replaces by type).
    app.add_resource(GAS);
    app.add_resource(EosResource(Arc::new(GAS)));
    app.add_resource(VISC);
    app.add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(
        BoundaryRegistry::default()
            .with_axis(0, SlipWall)
            .with_axis(1, SlipWall)
            .with_axis(2, SlipWall),
    ))
    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: None,
        viscous: true,
        muscl: false,
    }));
    app.prepare();

    let (g_cells, g_halo) = {
        let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
        (mesh.n_local_cells() as f64, halo_recv_cells(&mesh) as f64)
    };

    for _ in 0..EVOLVE_STEPS {
        for _ in 0..RK3_SUBSTEPS {
            app.run();
        }
    }

    let (dump, ke) = {
        let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
        let reg = app.get_resource_ref::<FieldRegistry>().expect("FieldRegistry");
        let state = reg.expect::<CfdState>("CfdState");
        let [ni, nj, nk] = mesh.dims();
        let mut dump = String::from("gi,gj,gk,rho,rho_u,rho_v,rho_w,rho_e\n");
        let mut ke = 0.0;
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let (gi, gj, gk) = global_label(mesh.cell_centroid(c));
                    let u = state.u[c];
                    ke += u.kinetic_energy() * mesh.cell_volume(c);
                    dump.push_str(&format!(
                        "{gi},{gj},{gk},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
                        u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e
                    ));
                }
            }
        }
        (dump, ke)
    };

    let g_cells_total = all_reduce_sum(&app, g_cells);
    let g_halo_total = all_reduce_sum(&app, g_halo);
    let g_ke = all_reduce_sum(&app, ke);
    let (final_t, steps) = {
        let s = app.get_resource_ref::<SolverState>().expect("SolverState");
        (s.time, s.step)
    };

    std::fs::create_dir_all(out).expect("create results dir");
    std::fs::write(out.join(format!("evolved_np{size}_rank{rank}.csv")), dump)
        .expect("write evolved dump");

    if rank != 0 {
        return true;
    }

    let mut res = Results::new("evolved");
    let case = format!("np{size}");
    res.note(&case, "cells_total", g_cells_total);
    res.note(&case, "halo_recv_cells", g_halo_total);
    res.note(&case, "kinetic_energy", g_ke);
    res.note(&case, "final_time", final_t);
    res.require(
        &case,
        "cells_match_global_grid",
        (g_cells_total - (N * N * N) as f64).abs() < 0.5,
        g_cells_total,
    );
    res.require(&case, "halo_nonvacuous", size == 1 || g_halo_total > 0.0, g_halo_total);
    res.require(&case, "steps_completed", steps as usize == EVOLVE_STEPS, steps as f64);
    // The flow must actually have decayed, or the gate is comparing the IC.
    // ∫½ρ|u|² over the unit cube = ρ(U²/8 + W²/16), since ∫sin² = ∫cos² = ½ per
    // axis (u and v each give U²/8 · ½·2; w gives W²/2 · (1/2)³).
    let ke0 = RHO0 * (U0 * U0 / 8.0 + W0 * W0 / 16.0);
    res.require(&case, "kinetic_energy_decayed", g_ke < ke0, g_ke / ke0);

    let summary = out.join(format!("evolved_summary_np{size}.csv"));
    std::fs::write(
        &summary,
        format!(
            "ranks,cells,halo_recv,kinetic_energy,final_time,band_evolved\n\
             {},{},{},{:.17e},{:.17e},{:.17e}\n",
            size, g_cells_total as u64, g_halo_total as u64, g_ke, final_t, BAND_EVOLVED
        ),
    )
    .expect("write evolved summary");
    println!("wrote {}", summary.display());
    res.finish(out, &format!("evolved_np{size}"))
}

// ─── Entry point ─────────────────────────────────────────────────────────────

fn usage() -> ! {
    eprintln!(
        "usage: bench_viscous_ranks <gate> [--out DIR] [--no-grad-halo]\n\
         gates:\n\
         \x20 viscous-rhs   one viscous assembly from the closed form; bitwise across rank counts\n\
         \x20 evolved       {EVOLVE_STEPS} viscous SSP-RK3 steps; banded across rank counts\n\
         options:\n\
         \x20 --no-grad-halo  suppress the gradient exchange (negative control for viscous-rhs)"
    );
    std::process::exit(64);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        usage();
    }
    let gate = args[0].clone();
    let mut out = std::path::PathBuf::from("examples/bench_viscous_ranks/results");
    let mut grad_halo = true;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out = std::path::PathBuf::from(args.get(i).unwrap_or_else(|| usage()));
            }
            "--no-grad-halo" => grad_halo = false,
            _ => usage(),
        }
        i += 1;
    }

    let ok = match gate.as_str() {
        "viscous-rhs" => gate_viscous_rhs(&out, grad_halo),
        "evolved" => gate_evolved(&out),
        _ => usage(),
    };

    grass_mpi::finalize_mpi();

    if !ok {
        std::process::exit(1);
    }
}
