//! **Whole-domain conservation of the viscous operator on a triply periodic
//! decaying shear layer, at 1, 2, 4 and 8 MPI ranks.**
//!
//! This is a *verification* gate, not a validation: there is no experiment and
//! no external reference solution. The exact answer is known a priori — in a
//! domain with no boundary at all, total mass, all three momentum components and
//! total energy are **exact invariants of the discrete system**, because every
//! face is interior, every interior face is scattered twice with opposite sign,
//! and so `Σ_c V_c du_c/dt` telescopes to nothing. Any drift is round-off or a
//! bug.
//!
//! ## Why a periodic box, and what it buys over `bench_viscous_conservation`
//!
//! `examples/bench_verification`'s conservation gate and the walled box of
//! `examples/bench_viscous_conservation` both sit inside **slip or adiabatic
//! walls**. A wall gives the energy row a free pass: an adiabatic no-slip wall
//! has zero mass flux and zero heat flux by construction, so total energy comes
//! out invariant whether or not the viscous energy flux
//! `Σ_i τ_{i,d} ū_i − q_d` is assembled conservatively — the only face where it
//! could fail to telescope has been zeroed. The momentum rows are worse off
//! still: a wall exerts a real pressure and shear impulse, so momentum is *not*
//! an invariant there and cannot be gated at all.
//!
//! Remove the walls and all five rows become live at once. That is the entire
//! point of this file.
//!
//! ## Honest weakness, stated before the numbers
//!
//! **A periodic box is the easiest conservation test there is.** Every face is
//! an interior face, every flux is scattered twice from the same data, and the
//! telescoping identity is then almost arithmetically forced. A PASS here says
//! that the viscous flux assembly is a *difference of face fluxes* and that the
//! periodic halo delivers the same data to both sides of a face. It says
//! **nothing whatsoever about a wall** — not about `NoSlipWall`'s momentum
//! reflection, not about the adiabatic energy condition, not about the shear
//! stress a wall reports. The wall cases are the hard ones and they are not
//! tested here. See README §6 for the full list.
//!
//! ## What is actually measured
//!
//! | mode | what | ranks |
//! |---|---|---|
//! | `shear` | the gate: five conserved totals over `--steps` steps of a decaying periodic shear layer; `--inviscid` switches the viscous term off as a control | 1, 2, 4, 8 |
//! | `leaky` | **negative control**: the same box with axis z made zero-gradient instead of periodic, so the totals *must* drift far above the band | 1 |
//! | `seam` | **the minimal reproducer** for the energy row's FAIL: the same periodic seam face, measured from both of its sides, with no time integration in the measurement itself | 1 |
//! | `predicate` | the `cfd_boundary::validate_periodic_mesh` truth table that had to be fixed before `shear` could run on more than one rank | 1 |
//!
//! Every mode writes one JSON file into `--out`; `sweep.py` drives the rank
//! ladder, applies the cross-rank gates and regenerates the committed plots.
//!
//! ```text
//! cargo build --release -p dev_field_efvm \
//!     --bin bench_viscous_periodic_shear --features mpi_uniform
//! mpirun -np 4 target/release/bench_viscous_periodic_shear \
//!     --mode shear --n 32 --steps 400
//! ```

#![allow(clippy::needless_range_loop)]

#[cfg(not(feature = "mpi_uniform"))]
fn main() {
    eprintln!(
        "bench_viscous_periodic_shear needs real MPI. It does NOT need p4est, which is why it\n\
         takes `mpi_uniform` and not `mpi_backend`:\n\
       \n  cargo build --release -p dev_field_efvm \\\n\
         \x20     --bin bench_viscous_periodic_shear --features mpi_uniform\n\
         \x20 mpirun -np 4 target/release/bench_viscous_periodic_shear --mode shear\n\
       \n\
         Exiting 2 rather than 0: a validation gate that exits 0 without running is worse than\n\
         no gate."
    );
    std::process::exit(2);
}

#[cfg(feature = "mpi_uniform")]
fn main() {
    shear::run()
}

#[cfg(feature = "mpi_uniform")]
mod shear {
    use cfd_boundary::{BoundaryRegistry, Periodic, StructuredBoundaryPlugin};
    use cfd_eos::{Eos, IdealGas, Viscosity};
    use cfd_solver::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
        SolverState,
    };
    use cfd_state::{CfdState, ConsVar, PrimVar};
    use field_core::{
        CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity, StructuredMesh,
        UniformMesh, UniformMeshConfig, UniformMeshPlugin, Vec3,
    };
    use grass_app::prelude::*;
    use grass_mpi::{CommBackend, CommResource};
    use std::time::Instant;

    // ─── The problem ─────────────────────────────────────────────────────────
    //
    // A triply periodic cube of air carrying a sinusoidal shear layer plus two
    // cross modes, on top of a uniform drift. Every velocity component depends
    // on at least two coordinates, so every off-diagonal entry of ∂u_i/∂x_j is
    // non-zero from step 0 — that is the "live tangential derivative" the gate
    // needs, and it is what a 1-D shear profile (`u_x = A sin k y` alone) would
    // not give: there every tangential gradient is invariant along the axis a
    // rank split cuts, so the one-sided ghost-side tangential gradient would
    // agree with the two-sided one by accident.
    //
    //   u_x = U0 + A sin(k y) (1 + α cos(k z))
    //   u_y = V0 + A α sin(k x) cos(k z)
    //   u_z = W0 + A α sin(k x) sin(k y)
    //
    // with k = 2π/L. Each term is a product of sines/cosines of k x_i, so the
    // field and all its derivatives are exactly L-periodic on every axis, and
    // ∇·u = −A α k sin(k x) sin(k z) + A α k sin(k x) sin(k y) ≠ 0 — the
    // `−⅔ μ (∇·u) δ_ij` term of the Newtonian stress is therefore exercised, not
    // bypassed.

    /// Domain edge length [m]. Cubic box, so `k = 2π/L` on every axis.
    const L: f64 = 1.0;
    /// Shear amplitude [m/s]. `A/a₀ ≈ 0.1`, so the layer is low-Mach and smooth
    /// — no shocks, and the limiter is never the thing under test.
    const A_SHEAR: f64 = 34.0;
    /// Cross-mode amplitude, as a fraction of `A_SHEAR`. Large enough that the
    /// tangential derivatives are the same order as the normal ones.
    const ALPHA: f64 = 0.4;
    /// Uniform drift [m/s]. Deliberately non-zero, distinct and not mutually
    /// commensurate on all three axes: it makes every momentum total non-zero,
    /// so a *relative* drift is well defined on all three rows. A quiescent
    /// shear layer has `p_y = p_z = 0` exactly and the relative drift on those
    /// rows would be `0/0`.
    const DRIFT: [f64; 3] = [17.0, 11.0, 7.0];
    /// Background density [kg/m³] and pressure [Pa] — sea-level air.
    const RHO0: f64 = 1.225;
    const P0: f64 = 101_325.0;

    /// Dynamic viscosity [Pa·s]. **Far above air's 1.8e-5, on purpose.** The
    /// gate has to show that the *viscous* operator conserves, which means the
    /// viscous flux must be large compared with the round-off floor it is being
    /// measured against; at air's μ the layer would not decay measurably in any
    /// affordable number of steps and the gate would be vacuous. `Re = ρ A L/μ`
    /// ≈ 56 here, i.e. laminar and well resolved. `bench_stokes_first` makes the
    /// same choice for the same reason (`MU = 1`).
    const MU: f64 = 0.75;
    /// CFL used to pick the fixed `dt`.
    const CFL: f64 = 0.35;
    /// SSP-RK3 is three `app.run()` substeps per physical step.
    const RK3_SUBSTEPS: usize = 3;
    /// Machine epsilon for f64.
    const EPS: f64 = f64::EPSILON; // 2.220446049250313e-16
    /// Headroom factor applied to the round-off bound to get a pass band. One
    /// decade, the same convention `examples/bench_verification` uses.
    const HEADROOM: f64 = 10.0;

    /// Names of the five conserved rows, in the order `totals` returns them.
    const ROWS: [&str; 5] = ["mass", "p_x", "p_y", "p_z", "energy"];

    // ─── Declared pass bands, as a model in (cells, steps) ───────────────────

    /// Round-off bound on the *relative* drift of a conserved total.
    ///
    /// Two independent contributions, both derived before any run:
    ///
    /// 1. **Telescoping residual.** Each RK substage forms, per cell, a sum of
    ///    face fluxes whose exact cancellation is what conservation is. Over
    ///    `n_faces` interior faces one substage leaves `~sqrt(n_faces)·ε`
    ///    relative residual (random signs); accumulated as a random walk over
    ///    `n_sub` substages that is `sqrt(n_sub)·sqrt(n_faces)·ε`.
    /// 2. **Reduction.** The total itself is a naive sum of `n_cells` terms
    ///    followed by an MPI all-reduce, worth `~sqrt(n_cells)·ε`.
    ///
    /// Band = `HEADROOM · (sqrt(n_sub · n_faces) + sqrt(n_cells)) · ε`.
    ///
    /// On a triply periodic `n³` mesh **every** face is interior, so
    /// `n_faces = 3 n³` and `n_cells = n³`. Nothing in this file fits the band
    /// to a measurement; `n` and `steps` are the only inputs.
    pub fn band_drift(n: usize, steps: usize) -> f64 {
        let n_cells = (n * n * n) as f64;
        let n_faces = 3.0 * n_cells;
        let n_sub = (steps * RK3_SUBSTEPS) as f64;
        HEADROOM * EPS * ((n_sub * n_faces).sqrt() + n_cells.sqrt())
    }

    /// Round-off bound on the disagreement between two **rank counts** of the
    /// *initial* totals. Nothing has been integrated yet; the only difference is
    /// the order the `n³` cell contributions are summed in, which costs
    /// `~sqrt(n_cells)·ε` on each side.
    pub fn band_rank_initial(n: usize) -> f64 {
        let n_cells = (n * n * n) as f64;
        HEADROOM * EPS * 2.0 * n_cells.sqrt()
    }

    /// Round-off bound on the disagreement between two rank counts of the
    /// *final* totals. Each rank count's final total is within `band_drift` of
    /// its own initial total, and the two initial totals are within
    /// `band_rank_initial` of each other, so the triangle inequality gives
    /// `2·band_drift + band_rank_initial`.
    ///
    /// **This band is implied by conservation, not independent of it** — see the
    /// weakness note in README §6. It is still worth gating: it is the statement
    /// "the conserved quantity you get does not depend on how many ranks you
    /// used", which is what a downstream result relies on.
    pub fn band_rank_final(n: usize, steps: usize) -> f64 {
        2.0 * band_drift(n, steps) + band_rank_initial(n)
    }

    /// Non-vacuity floor: the kinetic energy must fall by at least this fraction
    /// over the run, or the viscous operator was not doing enough work for its
    /// conservation to have been measured at all.
    const BAND_KE_DROP_MIN: f64 = 0.01;
    /// Non-vacuity floor on the largest off-diagonal velocity gradient, as a
    /// fraction of the analytic initial value `A·α·k`. A tangential derivative
    /// that has decayed to nothing would make the gate blind to exactly the
    /// term it is meant to cover.
    const BAND_TANGENTIAL_MIN_FRAC: f64 = 0.25;

    // ─── Initial condition ───────────────────────────────────────────────────

    fn k_wave() -> f64 {
        2.0 * std::f64::consts::PI / L
    }

    /// Analytic velocity of the initial field at `x`.
    fn ic_velocity(x: Vec3) -> [f64; 3] {
        let k = k_wave();
        let (sx, _cx) = ((k * x[0]).sin(), (k * x[0]).cos());
        let (sy, _cy) = ((k * x[1]).sin(), (k * x[1]).cos());
        let cz = (k * x[2]).cos();
        [
            DRIFT[0] + A_SHEAR * sy * (1.0 + ALPHA * cz),
            DRIFT[1] + A_SHEAR * ALPHA * sx * cz,
            DRIFT[2] + A_SHEAR * ALPHA * sx * sy,
        ]
    }

    /// Uniform density and pressure, sinusoidal velocity. Uniform thermodynamic
    /// state on purpose: it keeps the acoustic field weak so the run stays smooth
    /// for the whole step budget, and it leaves the velocity field as the only
    /// thing the viscous operator can act on.
    fn ic_state(eos: IdealGas) -> impl Fn(Vec3) -> ConsVar + Send + Sync + 'static {
        move |x: Vec3| {
            let v = ic_velocity(x);
            eos.prim_to_cons(&PrimVar::new(
                RHO0,
                v[0],
                v[1],
                v[2],
                P0,
                P0 / (RHO0 * 287.058),
            ))
        }
    }

    /// The fixed timestep, from the analytic initial field and the mesh spacing.
    ///
    /// Fixed rather than CFL-driven so that *nothing* about the timestep can
    /// differ between rank counts. A CFL-driven `dt` is a min-reduction of
    /// `cfl / max_c λ_c` and is therefore bitwise rank-invariant **while the
    /// solutions agree** — but the whole reason this benchmark exists is that the
    /// viscous operator's tangential gradients are not yet bitwise rank-invariant
    /// (see README §6), so a CFL-driven `dt` would drift apart between layouts
    /// and confound the conservation measurement with a different step sequence.
    /// With a fixed `dt` any difference in a conserved total is a conservation
    /// error and nothing else.
    fn fixed_dt(n: usize) -> f64 {
        let h = L / n as f64;
        let eos = IdealGas::air();
        let t0 = P0 / (RHO0 * 287.058);
        let a = (eos.gamma * 287.058 * t0).sqrt();
        // Analytic bound on |u_i| over the whole domain, per axis.
        let v_max = [
            DRIFT[0].abs() + A_SHEAR * (1.0 + ALPHA),
            DRIFT[1].abs() + A_SHEAR * ALPHA,
            DRIFT[2].abs() + A_SHEAR * ALPHA,
        ];
        let mut lambda = 0.0;
        for i in 0..3 {
            lambda += (v_max[i] + a) / h;
        }
        // Viscous spectral radius, the same estimate `cfl_system` uses.
        let nu = MU / RHO0;
        lambda += 2.0 * nu * 3.0 / (h * h);
        CFL / lambda
    }

    // ─── App assembly ────────────────────────────────────────────────────────

    /// `periodic_z = false` is the negative control: axis z keeps the registry
    /// default (`SupersonicOutflow`, i.e. zero-gradient), which leaks mass,
    /// momentum and energy through both z faces.
    fn build_app(n: usize, periodic_z: bool, dt: f64, viscous: bool) -> App {
        let cfg = UniformMeshConfig {
            nx: n,
            ny: n,
            nz: n,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [L, L, L],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let periodicity = HaloPeriodicity::on([true, true, periodic_z]);
        let mut bcs = BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with_axis(1, Periodic);
        if periodic_z {
            bcs = bcs.with_axis(2, Periodic);
        }

        let eos = IdealGas::air();
        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            // The whole point of the goal: the mesh carries FIELD's periodic
            // rank-wrap, so the ghost band on every periodic axis has a real
            // owner — a peer rank where the process grid splits the axis, this
            // rank's own opposite interior layers where it does not.
            .add_plugins(UniformMeshPlugin::new(cfg).with_halo_periodicity(periodicity))
            .add_plugins(CfdStatePlugin::new(ic_state(eos)))
            .add_plugins(IdealGasPlugin)
            // `StructuredBoundaryPlugin` rather than `BoundaryPlugin`: it is the
            // one that calls `validate_periodic_mesh`, which is the predicate
            // this goal fixed. On a wrapped axis its `periodic_wrap_system` now
            // does nothing at all — correctly, because the `Halo` phase already
            // filled those ghosts from their true owner.
            .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
            // HLLC, not Rusanov: Rusanov's tangential dissipation on a face is
            // ~½ρa·h, an artificial viscosity far above the physical μ at these
            // grids, which would swamp the viscous flux the gate is about.
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: CFL,
                fixed_dt: Some(dt),
                viscous,
            }));
        app.add_resource(Viscosity::Constant(MU));
        app.prepare();
        app
    }

    // ─── Measurement ─────────────────────────────────────────────────────────

    /// Local (owned-cell) `(mass, p_x, p_y, p_z, energy)`.
    fn local_totals<M: FvMesh>(mesh: &M, state: &CfdState) -> [f64; 5] {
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

    /// Local owned-cell kinetic energy `∫ ½ρ|u|² dV`.
    fn local_kinetic<M: FvMesh>(mesh: &M, state: &CfdState) -> f64 {
        let mut ke = 0.0;
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let u = state.u[c];
            let v = mesh.cell_volume(c);
            ke += 0.5 * (u.rho_u * u.rho_u + u.rho_v * u.rho_v + u.rho_w * u.rho_w) / u.rho * v;
        }
        ke
    }

    /// Largest **off-diagonal** velocity gradient `|∂u_i/∂x_j|`, `i ≠ j`, over
    /// owned cells, by a centred difference on the cell-centre stencil. This is
    /// the non-vacuity probe for "the tangential derivative is live": the
    /// tangential face gradients inside `assemble_viscous` are averages of
    /// exactly these.
    fn local_max_tangential_grad(mesh: &UniformMesh, state: &CfdState) -> f64 {
        let [ni, nj, nk] = mesh.dims();
        let ng = mesh.n_ghost();
        let vel = |c: usize| -> [f64; 3] {
            let u = state.u[c];
            [u.rho_u / u.rho, u.rho_v / u.rho, u.rho_w / u.rho]
        };
        let mut worst = 0.0f64;
        for i in 0..ni {
            for j in 0..nj {
                for k in 0..nk {
                    // Raw (ghost-inclusive) index of this owned cell; +-1 on any
                    // axis is either another owned cell or a ghost the periodic
                    // halo has filled, so the stencil never leaves the array.
                    let raw = [i + ng, j + ng, k + ng];
                    for axis in 0..3 {
                        let h = mesh.spacing(axis, [i, j, k][axis]);
                        let mut lo = raw;
                        let mut hi = raw;
                        lo[axis] -= 1;
                        hi[axis] += 1;
                        let vl = vel(mesh.idx_raw(lo[0], lo[1], lo[2]));
                        let vh = vel(mesh.idx_raw(hi[0], hi[1], hi[2]));
                        for comp in 0..3 {
                            if comp == axis {
                                continue; // a diagonal entry, not a tangential one
                            }
                            worst = worst.max(((vh[comp] - vl[comp]) / (2.0 * h)).abs());
                        }
                    }
                }
            }
        }
        worst
    }

    fn global_totals(mesh: &UniformMesh, state: &CfdState, comm: &dyn CommBackend) -> [f64; 5] {
        let local = local_totals(mesh, state);
        let mut g = [0.0f64; 5];
        for r in 0..5 {
            g[r] = comm.all_reduce_sum_f64(local[r]);
        }
        g
    }

    /// Smallest owned-cell density, reduced across ranks. A positivity probe: a
    /// run that went non-physical has not measured conservation of anything.
    fn global_min_rho(mesh: &UniformMesh, state: &CfdState, comm: &dyn CommBackend) -> f64 {
        let mut m = f64::INFINITY;
        for c in 0..mesh.n_cells_total() {
            if mesh.is_local_cell(c) {
                m = m.min(state.u[c].rho);
            }
        }
        comm.all_reduce_min_f64(m)
    }

    struct Probe {
        step: usize,
        time: f64,
        totals: [f64; 5],
        kinetic: f64,
        min_rho: f64,
        max_tangential_grad: f64,
    }

    fn probe(app: &App, step: usize) -> Probe {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let time = app.get_resource_ref::<SolverState>().unwrap().time;
        let kinetic = comm.all_reduce_sum_f64(local_kinetic(&*mesh, &state));
        let max_tangential_grad = {
            let local = local_max_tangential_grad(&mesh, &state);
            // max via -min(-x): the backend exposes sum and min only.
            -comm.all_reduce_min_f64(-local)
        };
        Probe {
            step,
            time,
            totals: global_totals(&mesh, &state, &**comm),
            kinetic,
            min_rho: global_min_rho(&mesh, &state, &**comm),
            max_tangential_grad,
        }
    }

    // ─── JSON (hand-rolled; the repo's benches do the same) ──────────────────

    fn j_f64(x: f64) -> String {
        if x.is_finite() {
            format!("{x:.17e}")
        } else {
            "null".to_string()
        }
    }

    fn j_arr(v: &[f64]) -> String {
        let parts: Vec<String> = v.iter().map(|&x| j_f64(x)).collect();
        format!("[{}]", parts.join(","))
    }

    // ─── Mode `shear`: the gate ──────────────────────────────────────────────

    #[allow(clippy::too_many_lines)]
    fn mode_shear(
        n: usize,
        steps: usize,
        probe_every: usize,
        out: &std::path::Path,
        max_secs: f64,
        viscous: bool,
    ) {
        let dt = fixed_dt(n);
        let mut app = build_app(n, true, dt, viscous);
        let (rank, size, decomp) = {
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            (comm.rank(), comm.size(), comm.processor_decomposition())
        };
        // Prove the fixture is what the gate claims: FIELD's plan wraps all
        // three axes, and on more than one rank it really is decomposed.
        let (wraps_all, plan_is_serial, n_links, n_local_copies) = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let plan = mesh.halo_plan();
            let p = plan.periodicity();
            (
                p.axis(0) && p.axis(1) && p.axis(2),
                plan.is_serial(),
                plan.links.len(),
                plan.local_copies.len(),
            )
        };
        assert!(
            wraps_all,
            "the mesh must carry a periodic wrap on all three axes"
        );
        assert!(
            !plan_is_serial,
            "a periodic plan is never `is_serial` under FIELD's contract: it has local copies"
        );

        let t_start = Instant::now();
        let mut probes = vec![probe(&app, 0)];
        let band = band_drift(n, steps);
        if rank == 0 {
            println!(
                "── bench_viscous_periodic_shear: conservation on a triply periodic shear layer ──"
            );
            println!(
                "   n = {n}³ cells, {steps} SSP-RK3 steps, fixed dt = {dt:.6e} s, mu = {} Pa·s, \
                 viscous = {viscous}, ranks = {size} (grid {decomp:?})",
                MU
            );
            println!(
                "   links/rank = {n_links}, self-owned periodic blocks/rank = {n_local_copies}"
            );
            println!("   declared band on relative drift = {band:.4e}  (derived, see band_drift)");
        }

        let mut done = 0usize;
        let mut stop_reason = "completed";
        while done < steps {
            if t_start.elapsed().as_secs_f64() > max_secs {
                stop_reason = "timeout";
                break;
            }
            for _ in 0..RK3_SUBSTEPS {
                app.run();
            }
            done += 1;
            if done % probe_every == 0 || done == steps {
                probes.push(probe(&app, done));
            }
        }

        let t0 = probes[0].totals;
        let mut max_drift = [0.0f64; 5];
        for p in &probes {
            for r in 0..5 {
                let d = ((p.totals[r] - t0[r]) / t0[r]).abs();
                max_drift[r] = max_drift[r].max(d);
            }
        }
        let last = probes.last().unwrap();
        let ke0 = probes[0].kinetic;
        let ke_drop = (ke0 - last.kinetic) / ke0;
        // max_{i!=j} |du_i/dx_j| of the analytic IC is |du_x/dy|_max = A k (1 + alpha).
        let grad_ref = A_SHEAR * k_wave() * (1.0 + ALPHA);
        let grad_frac = last.max_tangential_grad / grad_ref;

        if rank == 0 {
            std::fs::create_dir_all(out).expect("create out dir");
            let mut s = String::new();
            s.push_str("{\n");
            s.push_str("  \"mode\": \"shear\",\n");
            s.push_str(&format!("  \"viscous\": {viscous},\n"));
            s.push_str(&format!("  \"n\": {n},\n"));
            s.push_str(&format!("  \"ranks\": {size},\n"));
            s.push_str(&format!(
                "  \"proc_grid\": [{},{},{}],\n",
                decomp[0], decomp[1], decomp[2]
            ));
            s.push_str(&format!("  \"steps_requested\": {steps},\n"));
            s.push_str(&format!("  \"steps_completed\": {done},\n"));
            s.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
            s.push_str(&format!("  \"dt\": {},\n", j_f64(dt)));
            s.push_str(&format!("  \"mu\": {},\n", j_f64(MU)));
            s.push_str(&format!(
                "  \"wall_secs\": {},\n",
                j_f64(t_start.elapsed().as_secs_f64())
            ));
            s.push_str(&format!("  \"halo_links_per_rank\": {n_links},\n"));
            s.push_str(&format!(
                "  \"halo_local_copies_per_rank\": {n_local_copies},\n"
            ));
            s.push_str(&format!("  \"band_drift\": {},\n", j_f64(band)));
            s.push_str(&format!(
                "  \"band_rank_initial\": {},\n",
                j_f64(band_rank_initial(n))
            ));
            s.push_str(&format!(
                "  \"band_rank_final\": {},\n",
                j_f64(band_rank_final(n, steps))
            ));
            s.push_str(&format!(
                "  \"band_ke_drop_min\": {},\n",
                j_f64(BAND_KE_DROP_MIN)
            ));
            s.push_str(&format!(
                "  \"band_tangential_min_frac\": {},\n",
                j_f64(BAND_TANGENTIAL_MIN_FRAC)
            ));
            s.push_str(&format!("  \"rows\": [\"{}\"],\n", ROWS.join("\",\"")));
            s.push_str(&format!("  \"totals_initial\": {},\n", j_arr(&t0)));
            s.push_str(&format!("  \"totals_final\": {},\n", j_arr(&last.totals)));
            s.push_str(&format!("  \"max_rel_drift\": {},\n", j_arr(&max_drift)));
            s.push_str(&format!("  \"ke_initial\": {},\n", j_f64(ke0)));
            s.push_str(&format!("  \"ke_final\": {},\n", j_f64(last.kinetic)));
            s.push_str(&format!("  \"ke_drop_rel\": {},\n", j_f64(ke_drop)));
            s.push_str(&format!("  \"min_rho_final\": {},\n", j_f64(last.min_rho)));
            s.push_str(&format!(
                "  \"max_tangential_grad_final\": {},\n",
                j_f64(last.max_tangential_grad)
            ));
            s.push_str(&format!(
                "  \"max_tangential_grad_initial\": {},\n",
                j_f64(probes[0].max_tangential_grad)
            ));
            s.push_str(&format!(
                "  \"tangential_grad_frac_of_analytic\": {},\n",
                j_f64(grad_frac)
            ));
            s.push_str(&format!("  \"host\": \"{}\",\n", host_tag()));
            s.push_str("  \"series\": [\n");
            let n_p = probes.len();
            for (idx, p) in probes.iter().enumerate() {
                s.push_str(&format!(
                    "    {{\"step\": {}, \"time\": {}, \"totals\": {}, \"ke\": {}, \"min_rho\": {}}}{}\n",
                    p.step,
                    j_f64(p.time),
                    j_arr(&p.totals),
                    j_f64(p.kinetic),
                    j_f64(p.min_rho),
                    if idx + 1 == n_p { "" } else { "," }
                ));
            }
            s.push_str("  ]\n}\n");
            let suffix = if viscous {
                String::new()
            } else {
                "_inviscid".to_string()
            };
            let path = out.join(format!("shear_n{n}_s{steps}_r{size}{suffix}.json"));
            std::fs::write(&path, s).expect("write json");
            println!("\n  rows: {ROWS:?}");
            println!("  max relative drift: {max_drift:?}");
            println!("  band:               {band:.4e}");
            println!("  KE drop:            {ke_drop:.4e}  (floor {BAND_KE_DROP_MIN:.1e})");
            println!(
                "  max |du_i/dx_j| i!=j: {:.4e}  = {:.3} x analytic initial {grad_ref:.4e}",
                last.max_tangential_grad, grad_frac
            );
            println!("  min rho:            {:.6}", last.min_rho);
            println!("  stop_reason:        {stop_reason}");
            println!("  wrote {}", path.display());
            println!(
                "\n  NOTE: the cross-rank gates live in sweep.py, which is the only place that\n\
                 \x20 sees more than one rank count. This binary gates nothing by itself."
            );
        }
    }

    // ─── Mode `leaky`: the negative control ──────────────────────────────────

    /// Same box, same IC, same steps — but axis z is zero-gradient instead of
    /// periodic. A zero-gradient ghost is a bit-copy of its owner, so the z-face
    /// flux is the exact physical flux of the interior state, and with `W0 = 7
    /// m/s` of drift that carries mass, momentum and energy straight out of the
    /// domain. The drift must then be **orders above** the band — if it is not,
    /// the gate has no power and a PASS in `shear` means nothing.
    fn mode_leaky(n: usize, steps: usize, out: &std::path::Path, max_secs: f64) {
        let dt = fixed_dt(n);
        let mut app = build_app(n, false, dt, true);
        let (rank, size) = {
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            (comm.rank(), comm.size())
        };
        assert_eq!(size, 1, "the negative control is serial: run it with -np 1");
        let t_start = Instant::now();
        let p0 = probe(&app, 0);
        let mut done = 0usize;
        let mut stop_reason = "completed";
        while done < steps {
            if t_start.elapsed().as_secs_f64() > max_secs {
                stop_reason = "timeout";
                break;
            }
            for _ in 0..RK3_SUBSTEPS {
                app.run();
            }
            done += 1;
        }
        let pf = probe(&app, done);
        let mut drift = [0.0f64; 5];
        for r in 0..5 {
            drift[r] = ((pf.totals[r] - p0.totals[r]) / p0.totals[r]).abs();
        }
        let band = band_drift(n, steps);
        if rank == 0 {
            std::fs::create_dir_all(out).expect("create out dir");
            let mut s = String::new();
            s.push_str("{\n  \"mode\": \"leaky\",\n");
            s.push_str(&format!("  \"n\": {n},\n"));
            s.push_str(&format!("  \"steps_requested\": {steps},\n"));
            s.push_str(&format!("  \"steps_completed\": {done},\n"));
            s.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
            s.push_str(&format!("  \"band_drift\": {},\n", j_f64(band)));
            s.push_str(&format!("  \"rows\": [\"{}\"],\n", ROWS.join("\",\"")));
            s.push_str(&format!("  \"rel_drift\": {},\n", j_arr(&drift)));
            s.push_str(&format!("  \"host\": \"{}\"\n", host_tag()));
            s.push_str("}\n");
            let path = out.join(format!("leaky_n{n}_s{steps}.json"));
            std::fs::write(&path, s).expect("write json");
            println!("── negative control: axis z zero-gradient, not periodic ──");
            println!("  rows:        {ROWS:?}");
            println!("  rel drift:   {drift:?}");
            println!("  band:        {band:.4e}");
            println!("  wrote {}", path.display());
        }
    }

    // ─── Mode `predicate`: the truth table the fix had to satisfy ────────────

    /// The `cfd_boundary::validate_periodic_mesh` truth table, measured rather
    /// than asserted in prose. This is the predicate the goal fixed: before the
    /// fix, row 2 and row 3 below were both refused, which is what made every
    /// periodic benchmark serial-only.
    fn mode_predicate(out: &std::path::Path) {
        use cfd_boundary::validate_periodic_mesh;
        use field_core::HaloTopology;

        let cfg = UniformMeshConfig {
            nx: 8,
            ny: 8,
            nz: 8,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [L, L, L],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let per = BoundaryRegistry::default().with_axis(0, Periodic);
        let mut rows: Vec<(String, bool, bool)> = Vec::new(); // (case, accepted, expected)

        // 1. undecomposed, no wrap: accepted (the rank-local slab copy is exact).
        let m = UniformMesh::from_config(&cfg);
        rows.push((
            "undecomposed/no-wrap".into(),
            validate_periodic_mesh(&m, &per).is_ok(),
            true,
        ));
        // 2. single rank built *with* the wrap: accepted, and note its plan is
        //    NOT `is_serial` — it carries local copies.
        let m =
            UniformMesh::from_config_periodic(&cfg, HaloTopology::FaceOnly, HaloPeriodicity::ALL);
        rows.push((
            "single-rank/wrapped".into(),
            validate_periodic_mesh(&m, &per).is_ok(),
            true,
        ));
        // 3. decomposed on the periodic axis, wrapped: accepted. THIS is the row
        //    the old predicate refused outright.
        let m = UniformMesh::try_from_config_decomposed_periodic(
            &cfg,
            [2, 1, 1],
            [0, 0, 0],
            HaloTopology::FaceOnly,
            HaloPeriodicity::only(0),
        )
        .expect("legal partition");
        rows.push((
            "decomposed/wrapped-on-periodic-axis".into(),
            validate_periodic_mesh(&m, &per).is_ok(),
            true,
        ));
        // 4. decomposed, periodic BC on an axis nothing wraps: still refused.
        let per_y = BoundaryRegistry::default().with_axis(1, Periodic);
        rows.push((
            "decomposed/periodic-axis-unwrapped".into(),
            validate_periodic_mesh(&m, &per_y).is_ok(),
            false,
        ));
        // 5. decomposed, no wrap at all: still refused (the historical case).
        let m = UniformMesh::from_config_decomposed(&cfg, [2, 1, 1], [0, 0, 0]);
        rows.push((
            "decomposed/no-wrap".into(),
            validate_periodic_mesh(&m, &per).is_ok(),
            false,
        ));
        // 6. no periodic BC at all: never constrained, however decomposed.
        let m = UniformMesh::from_config_decomposed(&cfg, [2, 2, 2], [1, 0, 1]);
        rows.push((
            "decomposed/no-periodic-bc".into(),
            validate_periodic_mesh(&m, &BoundaryRegistry::default()).is_ok(),
            true,
        ));

        println!("── validate_periodic_mesh truth table ──");
        let mut all_ok = true;
        let mut s = String::from("{\n  \"mode\": \"predicate\",\n  \"rows\": [\n");
        for (idx, (case, got, want)) in rows.iter().enumerate() {
            let ok = got == want;
            all_ok &= ok;
            println!(
                "  {case:<40} accepted={got:<5} expected={want:<5} {}",
                if ok { "PASS" } else { "FAIL" }
            );
            s.push_str(&format!(
                "    {{\"case\": \"{case}\", \"accepted\": {got}, \"expected\": {want}, \"status\": \"{}\"}}{}\n",
                if ok { "PASS" } else { "FAIL" },
                if idx + 1 == rows.len() { "" } else { "," }
            ));
        }
        s.push_str(&format!(
            "  ],\n  \"status\": \"{}\"\n}}\n",
            if all_ok { "PASS" } else { "FAIL" }
        ));
        std::fs::create_dir_all(out).expect("create out dir");
        let path = out.join("predicate.json");
        std::fs::write(&path, s).expect("write json");
        println!("  overall: {}", if all_ok { "PASS" } else { "FAIL" });
        println!("  wrote {}", path.display());
        if !all_ok {
            std::process::exit(1);
        }
    }

    // ─── Mode `seam`: the minimal reproducer for the energy FAIL ─────────────

    /// Measure, directly, that a periodic **seam** face is assigned **two
    /// different** viscous fluxes depending on which side of it you ask from.
    ///
    /// This is the mechanism behind the energy row's FAIL, isolated to four
    /// function calls and no time integration at all. `assemble_viscous` builds
    /// both faces of every cell from the canonical `(low, high)` pair, so an
    /// *interior* face is bit-identical from both of its owners and telescopes
    /// exactly. A **seam** face is different: it appears twice in the loop, once
    /// as `(last interior, high ghost)` and once as `(low ghost, first
    /// interior)`, and the ghost carries `has_grad == false`, so
    /// [`cfd_solver::viscous_face_flux`] falls into its `(true, false)` branch on
    /// one copy and its `(false, true)` branch on the other — taking the
    /// tangential gradient from the *last* interior cell in one and from the
    /// *first* in the other. Those two cells are `(n-1)h` apart, so the two
    /// fluxes differ at `O(h)`.
    ///
    /// Momentum survives this: for a face on axis `n` the tangential entries that
    /// reach `stress` are `∂u_n/∂x_j`, `j ≠ n`, and their seam mismatch sums to
    /// zero over the seam plane by periodicity in `x_j`. The **energy** flux is
    /// `Σ_i τ_{i,n} ū_i` — a *product* of the mismatched stress with the local
    /// velocity — and that does not sum to zero. Hence mass and all three
    /// momenta conserve to round-off while energy does not.
    fn mode_seam(n: usize, steps: usize, out: &std::path::Path) {
        use cfd_solver::{viscous_cell_states, viscous_face_flux};

        let dt = fixed_dt(n);
        let mut app = build_app(n, true, dt, true);
        {
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            assert_eq!(
                comm.size(),
                1,
                "the seam reproducer is serial: run it with -np 1"
            );
        }
        // A few steps first: the analytic initial condition of §2 is a sum of
        // separable modes in which every tangential entry that reaches the flux
        // happens to be independent of the normal axis, so the seam mismatch is
        // exactly zero at t = 0. It is NOT zero once the field is general, which
        // is why the drift in `--mode shear` starts out far below its eventual
        // size and then grows.
        for _ in 0..steps {
            for _ in 0..RK3_SUBSTEPS {
                app.run();
            }
        }

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(MU);
        let cells = viscous_cell_states(&*mesh, &state.u, None, &gas, &visc);
        let coord = cfd_solver::axis_centre_coords(&*mesh);
        let ng = mesh.n_ghost();
        let [ni, nj, nk] = mesh.dims();
        let dims = [ni, nj, nk];

        let mut rows = String::new();
        let mut worst_any = 0.0f64;
        for axis in 0..3 {
            let last = ng + dims[axis] - 1;
            let h_hi = coord[axis][last + 1] - coord[axis][last];
            let h_lo = coord[axis][ng] - coord[axis][ng - 1];
            let (a1, a2) = ((axis + 1) % 3, (axis + 2) % 3);
            let mut worst_e = 0.0f64;
            let mut worst_s = 0.0f64;
            let mut scale_e = 0.0f64;
            for p in 0..dims[a1] {
                for q in 0..dims[a2] {
                    let mut hi_side = [0usize; 3];
                    hi_side[a1] = ng + p;
                    hi_side[a2] = ng + q;
                    let mut lo_side = hi_side;
                    // Copy A: (last interior, high ghost) — the face as the last
                    // interior cell sees it.
                    hi_side[axis] = last;
                    let c_last = mesh.idx_raw(hi_side[0], hi_side[1], hi_side[2]);
                    hi_side[axis] = last + 1;
                    let c_ghost_hi = mesh.idx_raw(hi_side[0], hi_side[1], hi_side[2]);
                    // Copy B: (low ghost, first interior) — the same physical
                    // face as the first interior cell sees it.
                    lo_side[axis] = ng - 1;
                    let c_ghost_lo = mesh.idx_raw(lo_side[0], lo_side[1], lo_side[2]);
                    lo_side[axis] = ng;
                    let c_first = mesh.idx_raw(lo_side[0], lo_side[1], lo_side[2]);

                    let fa = viscous_face_flux(axis, &cells[c_last], &cells[c_ghost_hi], h_hi);
                    let fb = viscous_face_flux(axis, &cells[c_ghost_lo], &cells[c_first], h_lo);
                    worst_e = worst_e.max((fa.energy - fb.energy).abs());
                    scale_e = scale_e.max(fa.energy.abs()).max(fb.energy.abs());
                    for i in 0..3 {
                        worst_s = worst_s.max((fa.stress[i] - fb.stress[i]).abs());
                    }
                }
            }
            let rel = if scale_e > 0.0 {
                worst_e / scale_e
            } else {
                0.0
            };
            worst_any = worst_any.max(rel);
            println!(
                "  axis {axis}: seam faces {:>5}   max |ΔF_energy| = {worst_e:.6e} W/m²                   ({:.3e} relative)   max |Δτ| = {worst_s:.6e} Pa",
                dims[a1] * dims[a2],
                rel
            );
            rows.push_str(&format!(
                "    {{\"axis\": {axis}, \"faces\": {}, \"max_abs_d_energy_flux\": {}, \
\"max_rel_d_energy_flux\": {}, \"max_abs_d_stress\": {}}}{}\n",
                dims[a1] * dims[a2],
                j_f64(worst_e),
                j_f64(rel),
                j_f64(worst_s),
                if axis == 2 { "" } else { "," }
            ));
        }
        std::fs::create_dir_all(out).expect("create out dir");
        let mut s = String::from("{\n  \"mode\": \"seam\",\n");
        s.push_str(&format!("  \"n\": {n},\n  \"steps\": {steps},\n"));
        s.push_str(&format!(
            "  \"worst_rel_d_energy_flux\": {},\n",
            j_f64(worst_any)
        ));
        s.push_str(&format!("  \"host\": \"{}\",\n", host_tag()));
        s.push_str("  \"axes\": [\n");
        s.push_str(&rows);
        s.push_str("  ]\n}\n");
        let path = out.join(format!("seam_n{n}_s{steps}.json"));
        std::fs::write(&path, s).expect("write json");
        println!(
            "  worst relative two-sidedness of a seam face's energy flux: {worst_any:.4e}\n\
             \x20 (an interior face's is exactly 0 — see the rustdoc on mode_seam)"
        );
        println!("  wrote {}", path.display());
    }

    fn host_tag() -> String {
        std::env::var("MAC_RUN_HOST")
            .unwrap_or_else(|_| std::env::var("HOSTNAME").unwrap_or_else(|_| "unknown".into()))
    }

    // ─── CLI ─────────────────────────────────────────────────────────────────

    pub fn run() {
        let args: Vec<String> = std::env::args().collect();
        let mut mode = "shear".to_string();
        let mut n = 32usize;
        let mut steps = 400usize;
        let mut probe_every = 20usize;
        let mut max_secs = 1_800.0f64;
        let mut viscous = true;
        let mut out = std::path::PathBuf::from("examples/bench_viscous_periodic_shear/results");
        let mut i = 1;
        while i < args.len() {
            let take = |i: usize| -> String {
                args.get(i + 1)
                    .unwrap_or_else(|| panic!("{} needs a value", args[i]))
                    .clone()
            };
            match args[i].as_str() {
                "--mode" => {
                    mode = take(i);
                    i += 2;
                }
                "--n" => {
                    n = take(i).parse().expect("--n <usize>");
                    i += 2;
                }
                "--steps" => {
                    steps = take(i).parse().expect("--steps <usize>");
                    i += 2;
                }
                "--probe-every" => {
                    probe_every = take(i).parse().expect("--probe-every <usize>");
                    i += 2;
                }
                "--max-secs" => {
                    max_secs = take(i).parse().expect("--max-secs <f64>");
                    i += 2;
                }
                "--inviscid" => {
                    viscous = false;
                    i += 1;
                }
                "--out" => {
                    out = std::path::PathBuf::from(take(i));
                    i += 2;
                }
                other => panic!("unknown argument {other}"),
            }
        }
        assert!(n >= 8 && n % 2 == 0, "--n must be even and at least 8");
        assert!(probe_every >= 1);

        match mode.as_str() {
            "shear" => {
                mode_shear(n, steps, probe_every, &out, max_secs, viscous);
                grass_mpi::finalize_mpi();
            }
            "leaky" => {
                mode_leaky(n, steps, &out, max_secs);
                grass_mpi::finalize_mpi();
            }
            // `predicate` builds no App, so no comm backend and no MPI universe
            // exists to finalize.
            "seam" => {
                mode_seam(n, steps, &out);
                grass_mpi::finalize_mpi();
            }
            "predicate" => mode_predicate(&out),
            other => panic!("unknown --mode {other} (shear | leaky | seam | predicate)"),
        }
    }
}
