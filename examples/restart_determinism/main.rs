//! Restart determinism and rank-count invariance checks for the CFD tier.
//!
//! This is a VERIFICATION gate, not a validation: it compares the code to its
//! own uninterrupted / single-rank run, with no external reference. Both checks
//! are exact equality — there is no tolerance.
//!
//! Build + run (the `mpi_backend` feature is required; it pulls `field_p4est`,
//! so a p4est install is needed too — set `P4EST_PREFIX`):
//!   cargo build --release -p dev_field_efvm --bin restart_determinism --features mpi_backend
//!   mpirun -np 1 target/release/restart_determinism
//!   mpirun -np 2 target/release/restart_determinism
//!
//! The restart check writes a rank-local checkpoint after a completed step,
//! rebuilds the app, reads the checkpoint, continues, and requires the final
//! state to be bitwise-identical to an uninterrupted run. The rank-count check
//! advances a fixed smooth Euler problem and compares a coordinate-keyed digest
//! to the single-rank reference, so the same binary gates both np=1 and np=2.
//!
//! Both are `cfd_verify::Results` rows, so the gate writes one
//! `gate,case,metric,value,band,status` CSV (`--out DIR`, default
//! `examples/restart_determinism/results`) instead of only printing booleans,
//! each exactness claim carries a non-vacuity precondition beside it — a
//! bitwise comparison over zero owned cells, or a digest of zero, is satisfied
//! perfectly by a run that compared nothing — and the gate declares its two
//! cases up front so one that silently stopped running is a FAIL rather than an
//! invisible gap. See `cfd_verify::Results::expect_cases`.

#[cfg(not(feature = "mpi_backend"))]
fn main() {
    eprintln!("restart_determinism requires the `mpi_backend` feature:");
    eprintln!(
        "  cargo build --release -p dev_field_efvm --bin restart_determinism --features mpi_backend"
    );
    eprintln!("  mpirun -np 1 target/release/restart_determinism");
    eprintln!("  mpirun -np 2 target/release/restart_determinism");
}

#[cfg(feature = "mpi_backend")]
const CASE_RESTART: &str = "restart/checkpoint";
#[cfg(feature = "mpi_backend")]
const CASE_RANKS: &str = "ranks/fixed-problem";

/// The two cases this gate declares to `cfd_verify`. A literal rather than
/// anything derived from the two measurement calls below, deliberately: a
/// declaration generated from the same source as the measurements cannot catch
/// that source losing an entry.
#[cfg(feature = "mpi_backend")]
const CASES: [&str; 2] = [CASE_RESTART, CASE_RANKS];

#[cfg(feature = "mpi_backend")]
fn main() {
    use cfd_verify::Results;
    use grass_mpi::{world_rank, world_size};

    let rank = world_rank();
    let size = world_size();
    let out = out_dir();

    let restart = rd::restart_checkpoint_is_bitwise();
    let (rank_ok, digest) = rd::fixed_problem_digest_matches_reference();

    // Both measurements are reduced across the communicator inside `rd`, so
    // every rank holds the same numbers and reaches the same verdict. Rank 0
    // owns the sink because it writes the CSV; the others re-derive the verdict,
    // which is what keeps `mpirun`'s exit status what it was. (The restart
    // comparison used to be purely rank-local, so a mismatch on rank 1 only
    // failed rank 1; it is now summed, so it fails every rank and appears in the
    // CSV. `mpirun`'s own status is non-zero either way.)
    let verdict = if rank == 0 {
        let mut res = Results::new("restart_determinism").expect_cases(&CASES);
        println!("------------------------------------------------");
        println!("CFD restart/determinism verification on {size} rank(s)");
        println!("------------------------------------------------");

        res.note(CASE_RESTART, "owned_cells_compared", restart.cells);
        // A bitwise comparison over zero cells is satisfied perfectly and means
        // nothing. There was no such row before.
        res.require(
            CASE_RESTART,
            "comparison_nonvacuous",
            restart.cells > 0.0,
            restart.cells,
        );
        res.require(
            CASE_RESTART,
            "ranks_with_solver_state_mismatch",
            restart.header_mismatch_ranks == 0.0,
            restart.header_mismatch_ranks,
        );
        res.require(
            CASE_RESTART,
            "cells_not_bitwise_identical",
            restart.mismatching_cells == 0.0,
            restart.mismatching_cells,
        );

        res.note(CASE_RANKS, "ranks", f64::from(size));
        res.note(CASE_RANKS, "digest_lo", digest.0);
        res.note(CASE_RANKS, "digest_hi", digest.1);
        // A digest of (0, 0) matches nothing real; the reference is non-zero, so
        // this would be caught anyway, but a zero digest means "no owned cells
        // were hashed" and that is a different defect worth naming.
        res.require(
            CASE_RANKS,
            "digest_nonvacuous",
            digest.0 > 0.0 && digest.1 > 0.0,
            digest.0,
        );
        res.require(
            CASE_RANKS,
            "digest_matches_reference",
            rank_ok,
            digest.0 - rd::FIXED_DIGEST_REF.0,
        );

        let ok = res.finish(&out);
        // One CSV per rank count, so a later run cannot clobber an earlier
        // one's evidence. Same convention as `bench_verification`'s MPI gates:
        // `Results::finish` writes `<gate>.csv` and the caller renames it.
        let _ = std::fs::rename(
            out.join("restart_determinism.csv"),
            out.join(format!("restart_determinism_np{size}.csv")),
        );
        ok
    } else {
        restart.ok() && rank_ok && digest.0 > 0.0 && digest.1 > 0.0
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
    std::path::PathBuf::from("examples/restart_determinism/results")
}

#[cfg(feature = "mpi_backend")]
mod rd {
    use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
    use cfd_eos::{Eos, IdealGas};
    use cfd_solver::diagnostics::owned_cells;
    use cfd_solver::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
        SolverState,
    };
    use cfd_state::{CfdState, ConsVar, PrimVar};
    use field_core::{
        BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, UniformMesh, UniformMeshConfig,
        Vec3,
    };
    use grass_app::prelude::*;
    use grass_mpi::CommResource;
    use std::fs;
    use std::path::PathBuf;

    const STEPS_TOTAL: usize = 10;
    const STEPS_CHECKPOINT: usize = 5;
    pub const FIXED_DIGEST_REF: (f64, f64) = (21_398_001_286.0, 21_099_935_807.0);

    /// What [`restart_checkpoint_is_bitwise`] measured. Every field is summed
    /// across the communicator, so every rank holds the same numbers.
    ///
    /// The pre-sink code returned a bare rank-local bool. Three numbers instead
    /// of one bool, because the sink's `require` rows want the quantity that
    /// motivated each verdict: how many cells were compared at all (the
    /// non-vacuity half), how many ranks disagreed on the solver state, and how
    /// many cells differed.
    pub struct Restart {
        /// Ranks whose `SolverState`/mesh header did not match. Was the early
        /// `return false` in the old `same_local_state`.
        pub header_mismatch_ranks: f64,
        /// Owned cells of the uninterrupted run that were compared, summed.
        pub cells: f64,
        /// Compared cells that were not bit-identical (or not owned by the
        /// resumed run), summed.
        pub mismatching_cells: f64,
    }

    impl Restart {
        /// The verdict the old rank-local bool carried, plus the non-vacuity
        /// condition that did not exist before.
        pub fn ok(&self) -> bool {
            self.header_mismatch_ranks == 0.0 && self.mismatching_cells == 0.0 && self.cells > 0.0
        }
    }

    fn mesh_config() -> UniformMeshConfig {
        UniformMeshConfig {
            nx: 16,
            ny: 4,
            nz: 2,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 0.25, 0.125],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    fn boundaries() -> BoundaryRegistry {
        let mut bcs = BoundaryRegistry::default();
        for side in [
            BoundarySide::YLo,
            BoundarySide::YHi,
            BoundarySide::ZLo,
            BoundarySide::ZHi,
        ] {
            bcs.set(side, SlipWall);
        }
        bcs
    }

    fn initial_state(x: Vec3) -> ConsVar {
        let eos = IdealGas::air();
        let r2 = (x[0] - 0.5).powi(2) + 16.0 * (x[1] - 0.125).powi(2);
        let bump = (-80.0 * r2).exp();
        let rho = 1.0 + 0.04 * bump;
        let u = 9.0 + 0.7 * (2.0 * std::f64::consts::PI * x[0]).sin();
        let v = 0.15 * (4.0 * std::f64::consts::PI * x[1]).cos();
        let p = 100_000.0 * (1.0 + 0.03 * bump);
        eos.prim_to_cons(&PrimVar::new(rho, u, v, 0.0, p, p / (rho * 287.058)))
    }

    fn build_app() -> App {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins {
            mesh: mesh_config(),
        })
        .add_plugins(CfdStatePlugin::new(initial_state))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(boundaries()))
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: Some(2.0e-5),
            viscous: false,
        }));
        app.prepare();
        app
    }

    fn run_steps(app: &mut App, n: usize) {
        for _ in 0..n {
            app.run();
        }
    }

    pub fn restart_checkpoint_is_bitwise() -> Restart {
        let mut continuous = build_app();
        run_steps(&mut continuous, STEPS_TOTAL);

        let mut restarted = build_app();
        run_steps(&mut restarted, STEPS_CHECKPOINT);
        let path = checkpoint_path(&restarted);
        write_checkpoint(&restarted, &path).expect("write checkpoint");

        let mut resumed = build_app();
        read_checkpoint(&mut resumed, &path).expect("read checkpoint");
        let _ = fs::remove_file(&path);
        run_steps(&mut resumed, STEPS_TOTAL - STEPS_CHECKPOINT);

        let local = compare_local_state(&continuous, &resumed);
        // Reduce, so the CSV speaks for every rank and every rank reaches the
        // same verdict. `continuous`'s comm is as good as any: all three apps
        // are built from the same `mesh_config` on the same communicator.
        let comm = continuous.get_resource_ref::<CommResource>().unwrap();
        Restart {
            header_mismatch_ranks: comm.all_reduce_sum_f64(if local.header_ok { 0.0 } else { 1.0 }),
            cells: comm.all_reduce_sum_f64(local.cells as f64),
            mismatching_cells: comm.all_reduce_sum_f64(local.mismatching as f64),
        }
    }

    pub fn fixed_problem_digest_matches_reference() -> (bool, (f64, f64)) {
        let mut app = build_app();
        run_steps(&mut app, STEPS_TOTAL);
        let digest = state_digest(&app);
        (digest == FIXED_DIGEST_REF, digest)
    }

    fn checkpoint_path(app: &App) -> PathBuf {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        std::env::temp_dir().join(format!(
            "test_cfd_restart_{}_rank{}.bin",
            std::process::id(),
            comm.rank()
        ))
    }

    fn write_checkpoint(app: &App, path: &PathBuf) -> std::io::Result<()> {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let solver = app.get_resource_ref::<SolverState>().unwrap();

        let mut bytes = Vec::new();
        bytes.extend_from_slice(b"CFDRST01");
        bytes.extend_from_slice(&solver.dt.to_le_bytes());
        bytes.extend_from_slice(&solver.time.to_le_bytes());
        bytes.extend_from_slice(&solver.step.to_le_bytes());
        bytes.push(match solver.rk_stage {
            cfd_solver::RkStage::First => 0,
            cfd_solver::RkStage::Second => 1,
            cfd_solver::RkStage::Third => 2,
        });
        write_cons_vec(&mut bytes, &state.u);
        write_cons_vec(&mut bytes, &state.rhs);
        write_cons_vec(&mut bytes, &state.u0);
        fs::write(path, bytes)
    }

    fn read_checkpoint(app: &mut App, path: &PathBuf) -> std::io::Result<()> {
        let bytes = fs::read(path)?;
        let mut cursor = Cursor {
            bytes: &bytes,
            pos: 0,
        };
        assert_eq!(cursor.take(8), b"CFDRST01");

        let solver = SolverState {
            dt: cursor.f64(),
            time: cursor.f64(),
            step: cursor.u64(),
            rk_stage: match cursor.u8() {
                0 => cfd_solver::RkStage::First,
                1 => cfd_solver::RkStage::Second,
                2 => cfd_solver::RkStage::Third,
                other => panic!("bad checkpoint rk stage {other}"),
            },
        };
        app.add_resource(solver);

        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.get_mut::<CfdState>().unwrap();
        read_cons_vec(&mut cursor, &mut state.u);
        read_cons_vec(&mut cursor, &mut state.rhs);
        read_cons_vec(&mut cursor, &mut state.u0);
        assert_eq!(cursor.pos, bytes.len());
        Ok(())
    }

    fn write_cons_vec(bytes: &mut Vec<u8>, v: &[ConsVar]) {
        bytes.extend_from_slice(&(v.len() as u64).to_le_bytes());
        for c in v {
            for x in [c.rho, c.rho_u, c.rho_v, c.rho_w, c.rho_e] {
                bytes.extend_from_slice(&x.to_le_bytes());
            }
        }
    }

    fn read_cons_vec(cursor: &mut Cursor<'_>, out: &mut [ConsVar]) {
        let len = cursor.u64() as usize;
        assert_eq!(len, out.len(), "checkpoint vector length changed");
        for c in out {
            *c = ConsVar::new(
                cursor.f64(),
                cursor.f64(),
                cursor.f64(),
                cursor.f64(),
                cursor.f64(),
            );
        }
    }

    struct Cursor<'a> {
        bytes: &'a [u8],
        pos: usize,
    }

    impl<'a> Cursor<'a> {
        fn take(&mut self, n: usize) -> &'a [u8] {
            let start = self.pos;
            self.pos += n;
            &self.bytes[start..self.pos]
        }
        fn u8(&mut self) -> u8 {
            self.take(1)[0]
        }
        fn u64(&mut self) -> u64 {
            let mut b = [0u8; 8];
            b.copy_from_slice(self.take(8));
            u64::from_le_bytes(b)
        }
        fn f64(&mut self) -> f64 {
            let mut b = [0u8; 8];
            b.copy_from_slice(self.take(8));
            f64::from_le_bytes(b)
        }
    }

    /// Rank-local comparison of two apps' final state.
    struct LocalCompare {
        header_ok: bool,
        cells: usize,
        mismatching: usize,
    }

    /// The old `same_local_state`, counting instead of returning early.
    ///
    /// `header_ok == true && mismatching == 0` is exactly the bool it used to
    /// return; the cell loop now runs even when the header disagrees, so the
    /// CSV can say *how much* differed rather than only *that* something did.
    fn compare_local_state(a: &App, b: &App) -> LocalCompare {
        let mesh_a = a.get_resource_ref::<UniformMesh>().unwrap();
        let mesh_b = b.get_resource_ref::<UniformMesh>().unwrap();
        let reg_a = a.get_resource_ref::<FieldRegistry>().unwrap();
        let reg_b = b.get_resource_ref::<FieldRegistry>().unwrap();
        let state_a = reg_a.get::<CfdState>().unwrap();
        let state_b = reg_b.get::<CfdState>().unwrap();
        let solver_a = a.get_resource_ref::<SolverState>().unwrap();
        let solver_b = b.get_resource_ref::<SolverState>().unwrap();

        let header_ok = solver_a.step == solver_b.step
            && solver_a.time.to_bits() == solver_b.time.to_bits()
            && solver_a.dt.to_bits() == solver_b.dt.to_bits()
            && solver_a.rk_stage == solver_b.rk_stage
            && mesh_a.n_cells_total() == mesh_b.n_cells_total();

        // Owned cells of the uninterrupted run must be owned by the resumed run
        // too, and carry bit-identical state. (Both apps are built from the same
        // `mesh_config`, so the partitions are the same by construction; the
        // ownership check is what would catch it if they were not.)
        let mut cells = 0usize;
        let mut mismatching = 0usize;
        for c in owned_cells(&*mesh_a) {
            cells += 1;
            if c >= state_b.u.len()
                || !mesh_b.is_local_cell(c)
                || !same_cons(state_a.u[c], state_b.u[c])
            {
                mismatching += 1;
            }
        }
        LocalCompare {
            header_ok,
            cells,
            mismatching,
        }
    }

    fn state_digest(app: &App) -> (f64, f64) {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let cfg = mesh_config();
        let dx = (cfg.bounds_hi[0] - cfg.bounds_lo[0]) / cfg.nx as f64;
        let dy = (cfg.bounds_hi[1] - cfg.bounds_lo[1]) / cfg.ny as f64;
        let dz = (cfg.bounds_hi[2] - cfg.bounds_lo[2]) / cfg.nz as f64;

        let mut lo = 0.0f64;
        let mut hi = 0.0f64;
        for c in owned_cells(&*mesh) {
            let x = mesh.cell_centroid(c);
            let ix = ((x[0] - cfg.bounds_lo[0]) / dx).floor() as u64;
            let iy = ((x[1] - cfg.bounds_lo[1]) / dy).floor() as u64;
            let iz = ((x[2] - cfg.bounds_lo[2]) / dz).floor() as u64;
            let key = (ix << 32) ^ (iy << 16) ^ iz;
            for (component, bits) in [
                state.u[c].rho.to_bits(),
                state.u[c].rho_u.to_bits(),
                state.u[c].rho_v.to_bits(),
                state.u[c].rho_w.to_bits(),
                state.u[c].rho_e.to_bits(),
            ]
            .into_iter()
            .enumerate()
            {
                let h = splitmix64(key ^ ((component as u64) << 48) ^ bits);
                lo += (h & ((1u64 << 26) - 1)) as f64;
                hi += ((h >> 26) & ((1u64 << 26) - 1)) as f64;
            }
        }
        (comm.all_reduce_sum_f64(lo), comm.all_reduce_sum_f64(hi))
    }

    fn splitmix64(mut x: u64) -> u64 {
        x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^ (x >> 31)
    }

    fn same_cons(a: ConsVar, b: ConsVar) -> bool {
        a.rho.to_bits() == b.rho.to_bits()
            && a.rho_u.to_bits() == b.rho_u.to_bits()
            && a.rho_v.to_bits() == b.rho_v.to_bits()
            && a.rho_w.to_bits() == b.rho_w.to_bits()
            && a.rho_e.to_bits() == b.rho_e.to_bits()
    }
}
