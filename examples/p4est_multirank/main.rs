//! **Multi-rank** VERIFICATION of the cross-rank p4est ghost layer + halo
//! exchange. These are self-consistency invariants with no external reference,
//! so this is a verification gate, not a physical validation — see
//! `validation/manifest.toml`. It is still a real gate: it exits non-zero.
//!
//! p4est partitions the forest across MPI ranks; cells along a partition boundary
//! become each other's ghosts. This binary exercises the real exchange and checks:
//!   1. a uniform flow stays *exactly* uniform after many steps — if a single
//!      cross-rank ghost value were wrong, the flux at a partition-boundary face
//!      would be wrong and cells there would drift;
//!   2. a closed (slip-wall) box conserves total mass *globally* (summed across
//!      ranks) as a pressure pulse sloshes through the distributed mesh.
//!
//! Build + run (needs an MPI launcher; the normal `cargo test` path never touches
//! this — it compiles to a stub without the feature):
//!   cargo build --release -p dev_field_efvm --bin p4est_multirank --features mpi_backend
//!   mpirun -np 2 target/release/p4est_multirank
//!
//! Every check is a `cfd_verify::Results` row, so the gate writes one
//! `gate,case,metric,value,band,status` CSV (`--out DIR`, default
//! `examples/p4est_multirank/results`) instead of only printing booleans, and
//! the two non-vacuity preconditions that used to be hand-rolled `exit(1)`s —
//! `exchanged == 0` and `seam_faces == 0` — are now `require` rows that FAIL
//! the gate through the same mechanism as everything else. The gate also
//! declares its three cases up front, so a case that silently stopped running
//! is a FAIL rather than an invisible gap; see
//! `cfd_verify::Results::expect_cases`.
//!
//! Exits non-zero if any check fails, so `mpirun` propagates the failure.
#![allow(clippy::needless_range_loop)] // explicit axis/cell indexing reads clearest here

#[cfg(not(feature = "mpi_backend"))]
fn main() {
    eprintln!("p4est_multirank requires the `mpi_backend` feature and an MPI launcher:");
    eprintln!(
        "  cargo build --release -p dev_field_efvm --bin p4est_multirank --features mpi_backend"
    );
    eprintln!("  mpirun -np 2 target/release/p4est_multirank");
}

#[cfg(feature = "mpi_backend")]
const CASE_UNIFORM: &str = "uniform/partitioned";
#[cfg(feature = "mpi_backend")]
const CASE_MASS: &str = "mass/slipwall-box";
#[cfg(feature = "mpi_backend")]
const CASE_SEAM: &str = "seam/checkerboard";

/// The three cases this gate declares to `cfd_verify`. A literal rather than
/// anything derived from the three measurement calls below, deliberately: a
/// declaration generated from the same source as the measurements cannot catch
/// that source losing an entry, which is the whole reason `expect_cases` exists.
#[cfg(feature = "mpi_backend")]
const CASES: [&str; 3] = [CASE_UNIFORM, CASE_MASS, CASE_SEAM];

/// Pass band on the global relative mass drift of the closed box over 40 steps.
/// The same 1e-10 this gate has always applied; the only difference is that
/// `Results::check` compares `<=` where the inline test was `<`, so a drift of
/// *exactly* 1e-10 would now pass. Measured drift is ~1e-16, so nothing here
/// sits near that edge.
#[cfg(feature = "mpi_backend")]
const BAND_GLOBAL_MASS: f64 = 1e-10;

/// Pass band on the worst per-cell `|Σ area_normal| / ref_area`. The same 1e-9
/// applied inline before, with the same `<` -> `<=` caveat.
#[cfg(feature = "mpi_backend")]
const BAND_SEAM_CLOSURE: f64 = 1e-9;

#[cfg(feature = "mpi_backend")]
fn main() {
    use cfd_verify::Results;

    // Initialize MPI (via rsmpi) BEFORE the first ForestGrid::new — the p4est
    // shim's amr_init then cooperates with the already-running MPI_Init instead
    // of starting its own.
    let rank = grass_mpi::world_rank();
    let size = grass_mpi::world_size();
    let out = out_dir();

    let uni = mr::uniform_preserved_across_ranks();
    let mass = mr::mass_conserved_globally();
    let seam = mr::coarse_fine_seam_is_closed();

    // Every number above is an MPI reduction over the whole communicator, so
    // every rank holds the same values and can reach the same verdict. Rank 0
    // owns the sink because it writes the CSV; the other ranks re-derive the
    // verdict from the identical numbers, which is what makes them exit
    // non-zero too. The pre-sink code exited non-zero on the two *non-vacuity*
    // failures on rank 0 only, so those two conditions now fail every rank
    // rather than one — `mpirun`'s own exit status is unchanged either way.
    let verdict = if rank == 0 {
        let mut res = Results::new("p4est_multirank").expect_cases(&CASES);
        println!("─────────────────────────────────────────────");
        println!("p4est multi-rank verification on {size} rank(s)");
        println!("─────────────────────────────────────────────");

        res.note(CASE_UNIFORM, "ghost_cells_exchanged", uni.exchanged);
        // Was a hand-rolled `exit(1)` on rank 0. A multi-rank run that
        // exchanged no ghosts makes the uniformity row below vacuous: there is
        // no cross-rank face left for a wrong ghost value to spoil.
        res.require(
            CASE_UNIFORM,
            "ghost_exchange_nonvacuous",
            size == 1 || uni.exchanged > 0.0,
            uni.exchanged,
        );
        res.require(
            CASE_UNIFORM,
            "cells_off_uniform",
            uni.violations == 0.0,
            uni.violations,
        );

        res.note(CASE_MASS, "initial_mass", mass.mass0);
        res.check(CASE_MASS, "mass_rel_drift", mass.drift, BAND_GLOBAL_MASS);

        res.note(CASE_SEAM, "cross_rank_cf_faces", seam.faces);
        // Was the second hand-rolled `exit(1)`. A refinement seam that did not
        // straddle the partition means the closure row below tested only the
        // single-rank geometry.
        res.require(
            CASE_SEAM,
            "cross_rank_cf_nonvacuous",
            size == 1 || seam.faces > 0.0,
            seam.faces,
        );
        res.check(CASE_SEAM, "closure_residual", seam.worst, BAND_SEAM_CLOSURE);
        res.require(
            CASE_SEAM,
            "cells_off_uniform",
            seam.drift == 0.0,
            seam.drift,
        );

        let ok = res.finish(&out);
        // One CSV per rank count, so a later run cannot clobber an earlier
        // one's evidence. Same convention as `bench_verification`'s MPI gates:
        // `Results::finish` writes `<gate>.csv` and the caller renames it.
        let _ = std::fs::rename(
            out.join("p4est_multirank.csv"),
            out.join(format!("p4est_multirank_np{size}.csv")),
        );
        ok
    } else {
        uni.ok(size) && mass.ok() && seam.ok(size)
    };

    grass_mpi::finalize_mpi();
    if !verdict {
        std::process::exit(1);
    }
}

/// `--out DIR`, defaulting to this example's own `results/` directory — the
/// same convention `bench_verification` uses.
#[cfg(feature = "mpi_backend")]
fn out_dir() -> std::path::PathBuf {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return std::path::PathBuf::from(&args[i + 1]);
        }
        i += 1;
    }
    std::path::PathBuf::from("examples/p4est_multirank/results")
}

#[cfg(feature = "mpi_backend")]
mod mr {
    use cfd_boundary::{boundary_system, BoundaryRegistry, SlipWall};
    use cfd_eos::{Eos, EosResource, IdealGas};
    use cfd_riemann::Rusanov;
    use cfd_solver::diagnostics::{count_cells_beyond, total_mass};
    use cfd_solver::{
        cfl_generic_system, flux_system, halo_system, update_system, zero_rhs_system,
        EulerIntegrator, RiemannFluxResource, SolverConfig, SolverState, TimeIntegratorResource,
    };
    use cfd_state::{CfdState, PrimVar};
    use field_core::{
        register_field_data, BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
        MeshScheduleSet,
    };
    use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
    use grass_app::prelude::*;
    use grass_app::ScheduleSetupSet;
    use grass_mpi::CommResource;
    use grass_scheduler::Res;
    use std::sync::Arc;

    fn resize_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
        reg.resize_all(mesh.n_cells_total());
    }

    /// What [`uniform_preserved_across_ranks`] measured. Every field is already
    /// reduced across the whole communicator, so every rank holds the same
    /// values. `violations` replaces the bare `preserved` bool the gate used to
    /// return: the sink's `require` row wants the number that motivated the
    /// verdict, and "how many owned cells left the uniform state" is it.
    pub struct Uniform {
        pub violations: f64,
        pub exchanged: f64,
    }

    impl Uniform {
        /// The verdict the pre-sink `uniform_ok` bool carried, plus the
        /// non-vacuity condition that used to be a hand-rolled `exit(1)`.
        pub fn ok(&self, size: i32) -> bool {
            self.violations == 0.0 && (size == 1 || self.exchanged > 0.0)
        }
    }

    /// What [`mass_conserved_globally`] measured: the initial global mass and
    /// the relative drift over the run, both globally reduced.
    pub struct Mass {
        pub mass0: f64,
        pub drift: f64,
    }

    impl Mass {
        pub fn ok(&self) -> bool {
            self.drift <= super::BAND_GLOBAL_MASS
        }
    }

    /// What [`coarse_fine_seam_is_closed`] measured, globally reduced.
    pub struct Seam {
        /// Worst per-cell `|Σ area_normal| / ref_area` over all ranks.
        pub worst: f64,
        /// Owned cells that left the uniform state after 20 steps.
        pub drift: f64,
        /// Cross-rank coarse/fine faces, summed over ranks.
        pub faces: f64,
    }

    impl Seam {
        pub fn ok(&self, size: i32) -> bool {
            self.worst <= super::BAND_SEAM_CLOSURE
                && self.drift == 0.0
                && (size == 1 || self.faces > 0.0)
        }
    }

    /// The uniform state both uniform-flow checks below advect. Oblique to the
    /// grid on purpose, so a wrong face normal cannot cancel.
    fn uniform_state() -> cfd_state::ConsVar {
        IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 18.0, -7.0, 0.0, 100_000.0, 348.4))
    }

    /// Per-component **absolute** tolerance for "this cell is still carrying
    /// [`uniform_state`]", shared by both uniform-flow checks below. Absolute
    /// rather than relative because the reference state is fixed and known:
    /// rho = 1 kg/m^3, rho_u = 18 kg/m^2/s, rho_e ~ 2.5e5 J/m^3, so these are
    /// ~1e-9, ~6e-8 and ~4e-9 relative — far above round-off, far below any
    /// real flux error at a mis-exchanged face.
    ///
    /// The two transverse momenta are [`f64::INFINITY`], i.e. deliberately not
    /// part of this check — which is exactly what the two inline copies of this
    /// loop did before, and tightening them here would silently change what
    /// these gates assert. See `cfd_solver::diagnostics::count_cells_beyond`.
    const UNIFORM_TOL: [f64; 5] = [1e-9, 1e-6, f64::INFINITY, f64::INFINITY, 1e-3];

    fn base_layout() -> ForestLayout {
        ForestLayout {
            trees_x: 8,
            trees_y: 8,
            trees_z: 1,
            xmin: 0.0,
            xmax: 1.0,
            ymin: 0.0,
            ymax: 1.0,
            zmin: 0.0,
            zmax: 0.125,
            min_level: 0,
        }
    }

    /// Common solver wiring (inviscid Euler on the forest, with halo exchange).
    fn build_app(mesh: ForestMesh, bcs: BoundaryRegistry) -> App {
        let eos = IdealGas::air();
        let mut app = App::new();
        app.add_plugins(CommPlugin); // ← MPI backend under the feature
        app.add_plugins(FieldRegistryPlugin);
        app.add_resource(mesh);
        app.add_resource(EosResource(Arc::new(eos)));
        app.add_resource(RiemannFluxResource(Arc::new(Rusanov)));
        app.add_resource(TimeIntegratorResource(Arc::new(EulerIntegrator)));
        app.add_resource(SolverState::default());
        app.add_resource(SolverConfig {
            cfl: 0.2,
            fixed_dt: None,
            viscous: false,
        });
        app.add_resource(bcs);
        register_field_data!(app, CfdState::default());

        app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
        app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
        app.add_update_system(boundary_system::<ForestMesh>, MeshScheduleSet::Boundary);
        app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(flux_system::<ForestMesh>, MeshScheduleSet::Flux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
        app.prepare();
        app
    }

    /// Sum `local` across all ranks via the app's comm backend.
    fn all_reduce_sum(app: &App, local: f64) -> f64 {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        comm.0.all_reduce_sum_f64(local)
    }

    /// Build a partitioned forest, run uniform inviscid flow, and check that no
    /// cell drifted from the uniform state on ANY rank (reduced globally).
    /// Returns the globally reduced violation count and the global count of
    /// received halo cells, the second of which is what proves the test is
    /// non-vacuous.
    pub fn uniform_preserved_across_ranks() -> Uniform {
        let mut grid = ForestGrid::new(base_layout()).expect("forest");
        // Refinement triggers p8est_partition → leaves split across ranks, and
        // creates coarse/fine faces (some straddling the partition boundary).
        grid.refine(1, |cx, cy, _cz, _h| {
            ((cx - 0.5).powi(2) + (cy - 0.5).powi(2)).sqrt() < 0.3
        });
        let mesh = ForestMesh::new(grid);

        let u0 = uniform_state();

        let mut app = build_app(mesh, BoundaryRegistry::default()); // outflow
                                                                    // Count the halo cells this rank receives (proves cross-rank coupling).
        let local_recv = {
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            mesh.halo_plan()
                .links
                .iter()
                .map(|l| l.recv_cells.len())
                .sum::<usize>() as f64
        };
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut s = reg.get_mut::<CfdState>().unwrap();
            for u in s.u.iter_mut() {
                *u = u0;
            }
        }
        for _ in 0..30 {
            app.run();
        }

        // Owned cells that no longer carry the uniform state, counted locally
        // and summed globally below.
        let local_violations = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let s = reg.get::<CfdState>().unwrap();
            count_cells_beyond(&*mesh, &s, &u0, UNIFORM_TOL)
        };
        // Zero iff every cell on every rank held uniform.
        Uniform {
            violations: all_reduce_sum(&app, local_violations),
            exchanged: all_reduce_sum(&app, local_recv),
        }
    }

    /// Force coarse/fine interfaces to straddle the partition by refining a
    /// **checkerboard** of base cells to level 1 — every refined cell is ringed
    /// by coarse face-neighbours, so C/F interfaces blanket the domain and any
    /// SFC partition cut slices through some of them (true even at np=2). Then
    /// check every *local* cell is geometrically closed (Σ area_normal ≈ 0).
    ///
    /// This is the decisive cross-rank coarse/fine test: a coarse cell on the
    /// rank that owns it, whose fine neighbours live on another rank, is missing
    /// its fine sub-faces unless cross-rank C/F is handled — and an unclosed cell
    /// shows up *immediately*, no time-stepping needed.
    /// Returns the globally reduced closure residual, uniform-drift count and
    /// cross-rank coarse/fine face count.
    pub fn coarse_fine_seam_is_closed() -> Seam {
        let mut grid = ForestGrid::new(base_layout()).expect("forest");
        grid.refine(1, |cx, cy, _cz, h| {
            // Only level-0 cells (size > 0.1), checkerboard by base (i+j) parity.
            h > 0.1 && (((cx * 8.0).floor() as i64 + (cy * 8.0).floor() as i64) % 2 == 0)
        });
        let mesh = ForestMesh::new(grid);

        let u0 = uniform_state();
        let mut app = build_app(mesh, BoundaryRegistry::default());

        // (1) Static geometric closure: worst per-cell |Σ area_normal|, normalized
        //     by a face area so the tolerance is dimensionless. Non-zero at a
        //     coarse cell missing its remote fine sub-faces.
        let (worst, local_seam) = {
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let mut comp = vec![[0.0f64; 3]; mesh.n_cells_total()];
            mesh.for_each_face(&mut |f| {
                for d in 0..3 {
                    comp[f.owner][d] += f.area_normal[d];
                    if f.patch.is_none() && mesh.is_local_cell(f.other) {
                        comp[f.other][d] -= f.area_normal[d];
                    }
                }
            });
            let mut worst = 0.0f64;
            for c in 0..mesh.n_cells_total() {
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let s = mesh.cell_size_at(c);
                let ref_area = s[1] * s[2] + s[0] * s[2] + s[0] * s[1];
                let r = (comp[c][0].powi(2) + comp[c][1].powi(2) + comp[c][2].powi(2)).sqrt();
                worst = worst.max(r / ref_area);
            }
            (worst, mesh.cross_rank_refinement_faces() as f64)
        };

        // (2) Dynamic: uniform flow on the checkerboard must stay exactly uniform —
        //     the cross-rank C/F sub-fluxes must agree on both ranks and telescope.
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut s = reg.get_mut::<CfdState>().unwrap();
            for u in s.u.iter_mut() {
                *u = u0;
            }
        }
        for _ in 0..20 {
            app.run();
        }
        let local_drift = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let s = reg.get::<CfdState>().unwrap();
            count_cells_beyond(&*mesh, &s, &u0, UNIFORM_TOL)
        };

        let global_worst = {
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            -comm.0.all_reduce_min_f64(-worst) // max via -min(-x)
        };
        Seam {
            worst: global_worst,
            drift: all_reduce_sum(&app, local_drift),
            faces: all_reduce_sum(&app, local_seam),
        }
    }

    /// Build a partitioned closed (slip-wall) box, slosh a pressure pulse, and
    /// return the GLOBAL mass (summed across ranks) and its relative drift.
    pub fn mass_conserved_globally() -> Mass {
        let mut grid = ForestGrid::new(base_layout()).expect("forest");
        grid.refine(1, |cx, cy, _cz, _h| {
            (cx - 0.5).abs() < 0.25 && (cy - 0.5).abs() < 0.25
        });
        let mesh = ForestMesh::new(grid);

        let eos = IdealGas::air();
        let pulse = |x: field_core::Vec3| {
            let r2 = (x[0] - 0.5).powi(2) + (x[1] - 0.5).powi(2);
            let p = if r2 < 0.1 * 0.1 { 2.0e5 } else { 1.0e5 };
            eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, p, p / 287.058))
        };

        let mut bcs = BoundaryRegistry::default();
        for side in [
            BoundarySide::XLo,
            BoundarySide::XHi,
            BoundarySide::YLo,
            BoundarySide::YHi,
            BoundarySide::ZLo,
            BoundarySide::ZHi,
        ] {
            bcs.set(side, SlipWall);
        }
        let mut app = build_app(mesh, bcs);

        let local_mass = |app: &App| -> f64 {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let s = reg.get::<CfdState>().unwrap();
            total_mass(&*mesh, &s)
        };

        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let mut s = reg.get_mut::<CfdState>().unwrap();
            for c in 0..mesh.n_cells_total() {
                s.u[c] = pulse(mesh.cell_centroid(c));
            }
        }
        let mass0 = all_reduce_sum(&app, local_mass(&app));
        for _ in 0..40 {
            app.run();
        }
        let mass1 = all_reduce_sum(&app, local_mass(&app));

        Mass {
            mass0,
            drift: (mass1 - mass0).abs() / mass0,
        }
    }
}
