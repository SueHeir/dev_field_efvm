//! 1/2/4-rank MPI invariance verification for sub-cell area-preserving circular
//! nozzle flux weighting in `field_efvm_ibm::MovingNozzle` +
//! `field_efvm_ibm::MovingBodyIbmPlugin`.
//!
//! Runs a 3-D descending rigid body with an attached 3-D circular supersonic
//! nozzle whose exit aperture sits at a non-zero sub-cell offset and straddles
//! MPI subdomain seams. Works both serially (`cargo test -p field_efvm_ibm`)
//! and under real OpenMPI (`cargo test --release -p field_efvm_ibm
//! --features mpi_backend --test moving_nozzle_subcell_mpi_invariance --no-run`
//! followed by `mpirun -np 1/2/4`).
//!
//! Cross-rank invariance check protocol:
//! - Set `NOZZLE_MPI_WRITE_REF=<path>` on `np = 1` to record all global
//!   invariants in full `f64` precision.
//! - Set `NOZZLE_MPI_CHECK_REF=<path>` on `np = 2` and `np = 4` to assert
//!   that every global invariant agrees with `np = 1` within `1e-12` relative
//!   error and that the circular nozzle exit spans multiple MPI ranks.

use field_efvm_boundary::{BoundaryRegistry, StructuredBoundaryPlugin, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{
    FreshCellPolicy, IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingNozzleCells,
    MovingRigidBody, NozzleStateSpec, PrescribedMotion, RigidBodyShape,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::PrimVar;
use field_core::{BoundarySide, FieldDefaultPlugins, UniformMesh, UniformMeshConfig};
use grass_app::prelude::*;
use grass_mpi::CommResource;

#[test]
fn moving_nozzle_subcell_3d_mpi_rank_invariance() {
    let _mpi = cfd_test_harness::serialize_mpi();

    let gas = IdealGas::air();
    // Low-pressure ambient (p_e / p_amb ~ 12.8) so the Mach-2 nozzle exit is
    // strictly supersonic-upwind in HLLC on every face and rank.
    let p_amb = 5_000.0;
    let t_amb = 300.0;
    let rho_amb = p_amb / (gas.r_gas * t_amb);
    let amb = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));

    // 3-D domain 24 x 12 x 24: divisible by 2 and 4 so 2-rank ([2,1,1]) and
    // 4-rank ([2,2,1] or [2,1,2]) decompositions split the circular nozzle
    // aperture cleanly across MPI subdomain seams.
    let n_xz = 24usize;
    let h = 1.0 / n_xz as f64;
    let cfg = UniformMeshConfig {
        nx: n_xz,
        ny: 12,
        nz: n_xz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.8, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SupersonicOutflow)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with(BoundarySide::ZLo, SupersonicOutflow)
        .with(BoundarySide::ZHi, SupersonicOutflow);

    // Non-zero sub-cell offset so circular rim straddles both grid faces and MPI seams.
    let r_noz = 0.095;
    let exact_area = std::f64::consts::PI * r_noz * r_noz;
    let v_desc = -60.0;
    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::RoundedBox2D {
            half_extents: [0.35, 0.14],
            corner_radius: 0.02,
        },
        PrescribedMotion::ConstantVelocity {
            x0: [0.5 + 0.13 * h, 0.60, 0.5 - 0.21 * h],
            velocity: [0.0, v_desc, 0.0],
            angle_z: 0.0,
            omega_z: 0.0,
        },
    );

    let spec = NozzleStateSpec::TotalConditions {
        p0: 500_000.0,
        t0: 1200.0,
        mach_exit: 2.0,
    };
    let noz = MovingNozzle::new(0, [0.0, -0.14, 0.0], [0.0, -1.0, 0.0], r_noz, spec).into_3d();

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| amb))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.30,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], amb)
                .with_nozzles(vec![noz])
                .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
                .with_markers(32),
        );
    app.prepare();

    // Check global effective circular area and non-vacuous multi-rank splitting.
    let (rank, size, global_area, ranks_with_nozzle) = {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let noz_cells = app.get_resource_ref::<MovingNozzleCells>().unwrap();
        let g_area = comm.all_reduce_sum_f64(noz_cells.effective_area);
        let active_ranks =
            comm.all_reduce_sum_f64(if noz_cells.effective_area > 0.0 { 1.0 } else { 0.0 });
        (comm.rank(), comm.size(), g_area, active_ranks)
    };
    let area_rel = (global_area - exact_area).abs() / exact_area;
    assert!(
        area_rel < 1e-12,
        "global circular nozzle area mismatch at np={size}: got {global_area:.15e} vs exact {exact_area:.15e} (rel={area_rel:.3e})"
    );
    if size > 1 {
        assert!(
            ranks_with_nozzle >= 2.0,
            "non-vacuity: expected circular nozzle to span >= 2 ranks at np={size}, got {ranks_with_nozzle}"
        );
    }

    // Advance 12 full RK3 steps (36 substeps) so the descending body fires
    // across multiple steps and rank seams.
    for _ in 0..36 {
        app.run();
    }

    let (sim_time, global_budget) = {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        let local_b = *app.get_resource_ref::<IbmBudget>().unwrap();
        (ss.time, local_b.all_reduce(&*comm.0))
    };

    // Exact global discrete budget closure on every rank count.
    let err = global_budget.closure_error();
    let scale_m = global_budget.initial_fluid.rho.abs().max(1.0);
    let scale_p = scale_m * 300.0;
    let scale_e = global_budget.initial_fluid.rho_e.abs().max(1.0);
    let max_closure = (err.rho.abs() / scale_m)
        .max(err.rho_u.abs() / scale_p)
        .max(err.rho_v.abs() / scale_p)
        .max(err.rho_w.abs() / scale_p)
        .max(err.rho_e.abs() / scale_e);
    assert!(
        max_closure < 1e-12,
        "global IbmBudget closure failed at np={size}: max_closure={max_closure:.3e}"
    );

    // Verify analytical supersonic mass and momentum flux conservation under MPI
    // (quiescent ambient start-up shock causes <0.5% HLLC transient).
    let (rho_e, p_e, _, v_rel) = spec.evaluate(&gas);
    let v_world = v_rel + v_desc.abs();
    let mdot_analytic = rho_e * v_world * exact_area;
    let thrust_analytic = (rho_e * v_world * v_world + p_e) * exact_area;
    let mdot_meas = global_budget.nozzle_flux.rho / sim_time;
    let thrust_meas = -global_budget.nozzle_flux.rho_v / sim_time;
    let mdot_rel = (mdot_meas - mdot_analytic).abs() / mdot_analytic;
    let thrust_rel = (thrust_meas - thrust_analytic).abs() / thrust_analytic;
    assert!(
        mdot_rel < 5e-3,
        "MPI mdot conservation failed at np={size}: got {mdot_meas:.15e} vs {mdot_analytic:.15e} (rel={mdot_rel:.3e})"
    );
    assert!(
        thrust_rel < 5e-3,
        "MPI momentum-flux conservation failed at np={size}: got {thrust_meas:.15e} vs {thrust_analytic:.15e} (rel={thrust_rel:.3e})"
    );

    let invariants = [
        ("global_area", global_area),
        ("sim_time", sim_time),
        ("fluid_rho", global_budget.current_fluid.rho),
        ("fluid_rho_v", global_budget.current_fluid.rho_v),
        ("fluid_rho_e", global_budget.current_fluid.rho_e),
        ("nozzle_rho", global_budget.nozzle_flux.rho),
        ("nozzle_rho_v", global_budget.nozzle_flux.rho_v),
        ("nozzle_rho_e", global_budget.nozzle_flux.rho_e),
        ("wall_rho_v", global_budget.ibm_wall_flux.rho_v),
    ];

    if rank == 0 {
        eprintln!(
            "NOZZLE_SUBCELL_MPI np={size} active_ranks={ranks_with_nozzle:.0} area_rel={area_rel:.3e} mdot_rel={mdot_rel:.3e} thrust_rel={thrust_rel:.3e} closure={max_closure:.3e}"
        );

        if let Ok(path) = std::env::var("NOZZLE_MPI_WRITE_REF") {
            let mut text = String::new();
            for (k, v) in invariants {
                text.push_str(&format!("{k}={v:.17e}\n"));
            }
            std::fs::write(&path, text).expect("failed to write NOZZLE_MPI_WRITE_REF");
        }

        if let Ok(path) = std::env::var("NOZZLE_MPI_CHECK_REF") {
            let content =
                std::fs::read_to_string(&path).expect("failed to read NOZZLE_MPI_CHECK_REF");
            let mut max_rel = 0.0_f64;
            for (line, (name, val)) in content.lines().zip(invariants.iter()) {
                let (ref_name, ref_str) = line.split_once('=').expect("malformed ref line");
                assert_eq!(ref_name, *name);
                let ref_val: f64 = ref_str.parse().expect("malformed ref f64");
                let rel = (val - ref_val).abs() / ref_val.abs().max(1e-30);
                max_rel = max_rel.max(rel);
                assert!(
                    rel < 1e-12,
                    "MPI rank invariance failed for {name} at np={size}: got {val:.17e} vs np=1 {ref_val:.17e} (rel={rel:.3e})"
                );
            }
            eprintln!("NOZZLE_SUBCELL_MPI_INVARIANCE_PASS np={size} max_rel_err={max_rel:.3e}");
        }
    }

    drop(app);
    #[cfg(feature = "mpi_backend")]
    grass_mpi::finalize_mpi();
}
