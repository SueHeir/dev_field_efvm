//! # `bench_mms_order_forest` — the same MMS order test across a p4est 2:1 refinement jump, at 1/2/4 MPI ranks
//!
//! Companion to `bench_mms_order`. Same manufactured Euler solution (Roy2004MMS
//! Eq. (A1) form, see `mms.rs`), same MUSCL + SSP-RK3 scheme, but on a p4est
//! `ForestMesh` whose **left half is refined one extra level**, so a 2:1
//! coarse/fine seam runs down `x = L/2`, and run under MPI so p4est's partition
//! cuts the mesh — including, at more than one rank, the seam itself.
//!
//! Two questions, both asked by the goal this benchmark serves:
//!   1. does the observed order survive a refinement jump?
//!   2. does it survive domain decomposition, i.e. is it the same at 1, 2 and 4
//!      ranks?
//!
//! p4est's connectivity here is not periodic, so unlike the uniform ladder this
//! case uses **exact Dirichlet ghosts filled from the manufactured solution** —
//! which is what Roy2004MMS itself does (his §2.4: "the Euler simulations …
//! employ exact Dirichlet values for all primitive variables at the inflow
//! boundaries based on the specified manufactured solution").
//!
//! ```text
//! cargo build --release -p dev_field_efvm --bin bench_mms_order_forest --features mpi_backend
//! mpirun -np 2 target/release/bench_mms_order_forest --out-dir /tmp/mms
//! ```
//!
//! Exits non-zero if the declared band for `euler-muscl2-forest` is missed.

#[cfg(not(feature = "mpi_backend"))]
fn main() {
    eprintln!("bench_mms_order_forest needs the `mpi_backend` feature (p4est + MPI):");
    eprintln!(
        "  cargo build --release -p dev_field_efvm --bin bench_mms_order_forest --features mpi_backend"
    );
    eprintln!("  mpirun -np 2 target/release/bench_mms_order_forest");
    std::process::exit(2);
}

#[cfg(feature = "mpi_backend")]
mod mms;
#[cfg(feature = "mpi_backend")]
mod report;

#[cfg(feature = "mpi_backend")]
fn main() {
    forest::run();
}

#[cfg(feature = "mpi_backend")]
mod forest {
    use crate::mms::{Case, L};
    use crate::report::{self, Acc, AccRaw, Bands, Level};

    use cfd_eos::{EosResource, IdealGas};
    use cfd_riemann::Hllc;
    use cfd_solver::{
        cfl_generic_system, compute_slopes_system, halo_system, muscl_flux_system, source_system,
        update_system, zero_rhs_system, MusclSlopes, RiemannFluxResource, Rk3Integrator,
        SlopeLimiter, SolverConfig, SolverState, TimeIntegratorResource, VolumetricSource,
    };
    use cfd_state::CfdState;
    use field_core::{
        register_field_data, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
        MeshScheduleSet,
    };
    use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
    use grass_app::prelude::*;
    use grass_app::ScheduleSetupSet;
    use grass_mpi::CommResource;
    use grass_scheduler::Res;
    use std::sync::Arc;

    /// Five base resolutions; each level refines *both* halves by two, so the 2:1
    /// seam is present and identical in character at every level — which is what
    /// makes the refinement ratio r = 2 meaningful here.
    const DEFAULT_LEVELS: [usize; 5] = [8, 16, 32, 64, 128];
    /// Shorter than the uniform Euler ladder (1.25e-3 s): the forest's finest
    /// cells are half the base size, so the CFL step halves, and p4est's 3-D
    /// isotropic refinement multiplies the cell count. 5.0e-4 s is still
    /// ~0.4 domain flow-through times at u₀ = 800 m/s, and the order is set by
    /// the truncation error accumulated over a *fixed* end time, not by how far
    /// the flow has travelled (see the README).
    const T_FINAL: f64 = 5.0e-4;
    const CFL: f64 = 0.3;
    const PATH_ID: &str = "euler-muscl2-forest";

    /// The manufactured solution, as a resource, for the Dirichlet ghost fill.
    #[derive(Clone, Copy)]
    struct MmsBc(Case);

    fn resize_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
        reg.resize_all(mesh.n_cells_total());
    }

    fn init_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>, bc: Res<MmsBc>) {
        let case = bc.0;
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = case.state(mesh.cell_centroid(c));
        }
    }

    /// `Boundary`: fill every **physical**-boundary ghost from the manufactured
    /// solution evaluated at the ghost centroid.
    ///
    /// Only faces carrying a `patch` are touched, so cross-rank halo ghosts
    /// (`patch == None`, filled in the `Halo` phase) are left alone — otherwise
    /// this would overwrite the very data the MPI test exists to exercise.
    ///
    /// This cannot go through `cfd_boundary::BoundaryCondition`, whose signature
    /// is `ghost(interior, side, eos)` — it has no position argument, so a
    /// position-dependent Dirichlet state is not expressible through it. See the
    /// PROMOTE note in the README.
    fn mms_dirichlet_system(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>, bc: Res<MmsBc>) {
        let case = bc.0;
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        mesh.for_each_face(&mut |f| {
            if f.patch.is_some() {
                state.u[f.other] = case.state(mesh.cell_centroid(f.other));
            }
        });
    }

    /// A forest whose left half (`x < L/2`) sits one level finer than its right
    /// half, giving a 2:1 coarse/fine seam along `x = L/2`.
    ///
    /// `trees_z = 1` with `min_level = 0` keeps the base mesh one cell deep in
    /// `z` (p4est refines isotropically, so the refined half is two cells deep).
    /// The manufactured solution has no `z` dependence and `w ≡ 0`, so the `z`
    /// direction contributes no discretization error.
    fn build_forest(base_n: usize, refine_left: bool) -> ForestMesh {
        let n = base_n as i32;
        let layout = ForestLayout {
            trees_x: n,
            trees_y: n,
            trees_z: 1,
            xmin: 0.0,
            xmax: L,
            ymin: 0.0,
            ymax: L,
            zmin: 0.0,
            zmax: L / base_n as f64, // cubic base cells
            min_level: 0,
        };
        let mut grid = ForestGrid::new(layout).expect("p4est forest");
        if refine_left {
            grid.refine(1, |cx, _cy, _cz, _h| cx < 0.5 * L);
        }
        ForestMesh::new(grid)
    }

    fn build_app(mesh: ForestMesh, case: Case) -> App {
        let gas = IdealGas::air();
        let mut app = App::new();
        app.add_plugins(CommPlugin);
        app.add_plugins(FieldRegistryPlugin);
        app.add_resource(mesh);
        app.add_resource(gas);
        app.add_resource(EosResource(Arc::new(gas)));
        app.add_resource(RiemannFluxResource(Arc::new(Hllc)));
        app.add_resource(MusclSlopes::default());
        // Monotonized-central: minmod clips smooth extrema and cannot reach the
        // formal 2nd order (see `SlopeLimiter`).
        app.add_resource(SlopeLimiter::MonotonizedCentral);
        app.add_resource(TimeIntegratorResource(Arc::new(Rk3Integrator)));
        app.add_resource(SolverState::default());
        app.add_resource(SolverConfig { cfl: CFL, fixed_dt: None, viscous: false });
        app.add_resource(MmsBc(case));
        app.add_resource(VolumetricSource(Arc::new(move |x, _t| case.source(x))));
        register_field_data!(app, CfdState::default());

        app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
        app.add_setup_system(init_forest, ScheduleSetupSet::PostSetup);
        app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
        app.add_update_system(mms_dirichlet_system, MeshScheduleSet::Boundary);
        app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(compute_slopes_system::<ForestMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(muscl_flux_system::<ForestMesh>, MeshScheduleSet::Flux);
        app.add_update_system(source_system::<ForestMesh>, MeshScheduleSet::PostFlux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
        app.prepare();
        app
    }

    fn sum(app: &App, v: f64) -> f64 {
        app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_sum_f64(v)
    }
    fn max(app: &App, v: f64) -> f64 {
        -app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_min_f64(-v)
    }

    fn reduce(app: &App, r: AccRaw) -> AccRaw {
        let mut out = AccRaw { vol: sum(app, r.vol), cells: sum(app, r.cells as f64) as usize, ..Default::default() };
        for i in 0..4 {
            out.sum_abs[i] = sum(app, r.sum_abs[i]);
            out.sum_sq[i] = sum(app, r.sum_sq[i]);
            out.max_abs[i] = max(app, r.max_abs[i]);
            out.scale[i] = sum(app, r.scale[i]);
        }
        out
    }

    fn residual_norm(app: &App) -> f64 {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let (mut s, mut v) = (0.0, 0.0);
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let vol = mesh.cell_volume(c);
            s += state.rhs[c].rho_e * state.rhs[c].rho_e * vol;
            v += vol;
        }
        drop(state);
        drop(reg);
        drop(mesh);
        let (s, v) = (sum(app, s), sum(app, v));
        if v > 0.0 {
            (s / v).sqrt()
        } else {
            f64::NAN
        }
    }

    /// Diagnostics proving the run is non-vacuous: received halo cells and
    /// cross-rank coarse/fine faces, summed over ranks.
    fn topology_counts(app: &App) -> (u64, u64) {
        let (recv, cf) = {
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            (
                mesh.halo_plan().links.iter().map(|l| l.recv_cells.len()).sum::<usize>() as f64,
                mesh.cross_rank_refinement_faces() as f64,
            )
        };
        (sum(app, recv) as u64, sum(app, cf) as u64)
    }

    fn run_level(case: Case, base_n: usize, refine_left: bool) -> (Level, u64, u64) {
        let mesh = build_forest(base_n, refine_left);
        let mut app = build_app(mesh, case);
        let (halo_recv, cf_faces) = topology_counts(&app);

        app.run();
        let resid0 = residual_norm(&app);
        for _ in 1..3 {
            app.run();
        }
        loop {
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            if t >= T_FINAL {
                break;
            }
            for _ in 0..3 {
                app.run();
            }
        }
        let resid1 = residual_norm(&app);
        let (steps, t_final) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.step, ss.time)
        };

        let (raw, n_local, nonfinite) = {
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let mut acc = Acc::default();
            let mut nonfinite = 0.0f64;
            let mut n_local = 0.0f64;
            for c in 0..mesh.n_cells_total() {
                if !mesh.is_local_cell(c) {
                    continue;
                }
                n_local += 1.0;
                let got = state.u[c];
                if !(got.rho.is_finite() && got.rho > 0.0 && got.rho_e.is_finite()) {
                    nonfinite += 1.0;
                    continue;
                }
                let exact = case.state(mesh.cell_centroid(c));
                acc.add(&(got - exact), &exact, mesh.cell_volume(c));
            }
            (acc.raw(), n_local, nonfinite)
        };
        let nonfinite = sum(&app, nonfinite);
        let n_cells = sum(&app, n_local) as usize;
        assert!(
            nonfinite == 0.0,
            "forest MMS at base N={base_n} produced {nonfinite} non-physical cells — the run diverged"
        );
        let reduced = reduce(&app, raw);

        (
            Level {
                n: base_n,
                // The coarse-half cell size; the fine half is h/2. Both halve at
                // every level, so the refinement ratio is 2 either way.
                h: L / base_n as f64,
                n_cells,
                steps,
                t_final,
                residual_ratio: if resid0 > 0.0 { resid1 / resid0 } else { f64::NAN },
                full: Acc::from_raw(reduced),
                // A fixed geometric margin cannot exclude the interior 2:1 seam,
                // so there is no meaningful "boundary-free" region here.
                interior: None,
            },
            halo_recv,
            cf_faces,
        )
    }

    pub fn run() {
        let rank = grass_mpi::world_rank();
        let size = grass_mpi::world_size() as usize;
        let args: Vec<String> = std::env::args().collect();
        let get = |flag: &str| -> Option<String> {
            args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned()
        };
        let bands_path =
            get("--bands").unwrap_or_else(|| "examples/bench_mms_order/bands.toml".to_string());
        let out_dir =
            get("--out-dir").unwrap_or_else(|| "examples/bench_mms_order/results".to_string());
        let levels: Vec<usize> = match get("--levels") {
            Some(s) => s.split(',').map(|t| t.trim().parse().expect("bad --levels")).collect(),
            None => DEFAULT_LEVELS.to_vec(),
        };
        // `--uniform` is the *attribution control*, not a gate: it reruns the
        // identical driver (same exact-Dirichlet ghost fill, same scheme, same
        // end time, same ladder) on a p4est forest with **no** 2:1 refinement.
        // The only difference from the gated path is the `grid.refine` call, so
        // the difference in observed order between the two runs is attributable
        // to the refinement jump alone, and whatever order the control reaches
        // is the ceiling the Dirichlet boundary treatment imposes. It is
        // reported against the gated band for comparison but never changes the
        // exit status, because declaring a band for it after seeing the gated
        // path fail would be band-shopping.
        let control = args.iter().any(|a| a == "--uniform");
        let refine_left = !control;
        let path_id =
            if control { "euler-muscl2-forest-uniform-control" } else { PATH_ID };
        let bands = Bands::load(&bands_path);
        let band = bands.path(PATH_ID);
        let case = Case::euler();
        assert!(case.realizable());

        if rank == 0 {
            std::fs::create_dir_all(&out_dir).expect("cannot create output directory");
            if control {
                println!(
                    "bench_mms_order_forest on {size} rank(s): CONTROL — uniform p4est forest, NO 2:1 jump (diagnostic, ungated)"
                );
            } else {
                println!("bench_mms_order_forest on {size} rank(s): p4est 2:1 refinement jump");
            }
            println!("  base levels N = {levels:?}  (fine half at N/… one level finer)");
            println!("  t_final = {T_FINAL:e} s, CFL = {CFL}");
        }

        let mut rows: Vec<Level> = Vec::new();
        let mut halo_total = 0u64;
        let mut cf_total = 0u64;
        for &n in &levels {
            let t0 = std::time::Instant::now();
            let (lv, halo, cf) = run_level(case, n, refine_left);
            halo_total += halo;
            cf_total += cf;
            if rank == 0 {
                println!(
                    "  baseN={n:<4} cells={:<8} steps={:<7} L1(rho)={:.4e} Linf(rho)={:.4e} halo_recv={halo} xrank_cf_faces={cf} [{:.1}s]",
                    lv.n_cells,
                    lv.steps,
                    lv.full.norms()[0][0],
                    lv.full.norms()[0][2],
                    t0.elapsed().as_secs_f64(),
                );
            }
            rows.push(lv);
        }

        let (checks, ok) = report::verdict(&rows, band, &bands.global);
        let mut vacuous = false;
        if rank == 0 {
            report::print_report(path_id, band, &rows, &checks, ok);
            println!(
                "  cross-rank halo cells received (all levels, all ranks): {halo_total}"
            );
            println!("  cross-rank coarse/fine faces (all levels, all ranks): {cf_total}");
            if size > 1 && halo_total == 0 {
                eprintln!("FAIL: multi-rank run exchanged zero halo cells — the MPI check is vacuous");
                vacuous = true;
            }
            report::write_csv(&format!("{out_dir}/{path_id}.np{size}.csv"), path_id, size, &rows);
            if control {
                println!(
                    "\nbench_mms_order_forest CONTROL (np={size}): DIAGNOSTIC — no band is gated on this run"
                );
            } else {
                println!(
                    "\nbench_mms_order_forest (np={size}): {}",
                    if ok && !vacuous { "PASS" } else { "FAIL" }
                );
            }
        }
        grass_mpi::finalize_mpi();
        if !control && (!ok || vacuous) {
            std::process::exit(1);
        }
    }
}
