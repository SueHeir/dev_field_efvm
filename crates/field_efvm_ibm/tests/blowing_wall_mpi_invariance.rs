//! MPI rank-invariance verification for `field_efvm_ibm`'s
//! [`FieldValuedBlowingIbmPlugin`], [`SurfaceThermalBlowingField`],
//! [`build_blowing_surface_cells`], [`compute_blowing_area_scale`], and
//! [`compute_cfd_mass_balance`].
//!
//! Runs a 3-D supersonic channel flow over a multi-patch, spatially varying
//! thermal + blowing immersed wall (`y < 0.25`) that spans MPI subdomain
//! seams. Works both serially (`cargo test -p field_efvm_ibm`) and under real
//! OpenMPI (`cargo test --release -p field_efvm_ibm --features mpi_backend
//! --test blowing_wall_mpi_invariance --no-run` followed by `mpirun -np 1/2/4`).
//!
//! Cross-rank invariance check protocol:
//! - Set `BLOWING_MPI_WRITE_REF=<path>` on `np = 1` to record all 9 global
//!   invariants in full `f64` precision.
//! - Set `BLOWING_MPI_CHECK_REF=<path>` on `np = 2` and `np = 4` to assert
//!   that every global invariant agrees with `np = 1` within `1e-12` relative
//!   error and that the blowing surface actually spans multiple MPI ranks.

use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow, Symmetry,
};
use field_efvm_eos::{Eos, IdealGas, Prandtl};
use field_efvm_ibm::{
    build_blowing_surface_cells, compute_blowing_area_scale, compute_cfd_mass_balance,
    BlowingSurfaceCells, FieldValuedBlowingIbmPlugin, IbmGhostCells, IbmGhostInfo,
    MassBalanceConfig, SurfaceBlowingPatch, SurfaceThermalBlowingField, SurfaceThermalBlowingState,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;

#[test]
fn blowing_wall_3d_mpi_rank_invariance() {
    let _mpi = cfd_test_harness::serialize_mpi();

    let gas = IdealGas::air();
    let p_inf = 10_000.0;
    let t_inf = 300.0;
    let rho_inf = p_inf / (gas.r_gas * t_inf);
    let a_inf = (gas.gamma * gas.r_gas * t_inf).sqrt();
    let u_inf = 2.0 * a_inf;
    let prim_inf = PrimVar::new(rho_inf, u_inf, 0.0, 0.0, p_inf, t_inf);
    let cons_inf = gas.prim_to_cons(&prim_inf);
    let cons_stag = gas.prim_to_cons(&PrimVar::new(rho_inf, 0.0, 0.0, 0.0, p_inf, t_inf));

    // 3-D domain with nx=16, ny=8, nz=4 so 2-rank ([2,1,1]) and 4-rank ([2,2,1])
    // decompositions both split the blowing surface across MPI seams.
    let y_wall = 0.25;
    let cfg = UniformMeshConfig {
        nx: 16,
        ny: 8,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [2.0, 1.0, 0.5],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // Multi-patch triangulated blowing surface spanning x in [0.25, 1.75], z in [0, 0.5]
    let verts = [
        [0.25, y_wall, 0.0],
        [1.75, y_wall, 0.0],
        [1.75, y_wall, 0.5],
        [0.25, y_wall, 0.5],
    ];
    let tris = [[0, 1, 2], [0, 2, 3]];
    let blowing_patch =
        SurfaceBlowingPatch::from_triangle_mesh(0, &verts, &tris, |_idx, c, _n, _a| {
            let tw = 350.0 + 120.0 * (c[0] - 0.25);
            let mdot = 0.8 + 0.4 * (c[0] - 0.25);
            SurfaceThermalBlowingState::blowing(tw, mdot)
        });
    let non_blowing_patch = SurfaceBlowingPatch::uniform(1, t_inf, 0.0).with_blowing_enabled(false);
    let field = SurfaceThermalBlowingField::from_patches(
        vec![blowing_patch, non_blowing_patch],
        t_inf,
    );

    let walls = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: prim_inf.rho,
                u: prim_inf.u,
                v: prim_inf.v,
                w: prim_inf.w,
                p: prim_inf.p,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with(BoundarySide::ZLo, Symmetry)
        .with(BoundarySide::ZHi, Symmetry);

    let plugin = FieldValuedBlowingIbmPlugin::with_field(field).with_first_order_mirror(200.0);
    let solver_cfg = SolverConfig {
        cfl: 0.35,
        ..SolverConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg })
        .add_plugins(CfdStatePlugin::new(move |_| cons_inf))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        .add_plugins(plugin);
    app.prepare();

    let (rank, size, local_area, local_blow_cells) = {
        let mut ghosts = IbmGhostCells::default();
        let (blow_cells, local_area, rank, size) = {
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            let [ni, nj, nk] = mesh.dims();
            let ng = mesh.n_ghost();

            for c in 0..mesh.n_cells_total() {
                let cc = mesh.cell_centroid(c);
                let is_solid = cc[1] < y_wall;
                mask.solid[c] = is_solid;
                state.u[c] = if is_solid { cons_stag } else { cons_inf };
                state.rhs[c] = ConsVar::ZERO;
            }

            for k in 0..nk {
                for j in 0..nj {
                    for i in 0..ni {
                        let c = mesh.idx(i, j, k);
                        if !mask.solid[c] {
                            continue;
                        }
                        let c_up = mesh.idx_raw(i + ng, j + ng + 1, k + ng);
                        if mask.solid[c_up] {
                            continue;
                        }
                        let cc = mesh.cell_centroid(c);
                        let dist = y_wall - cc[1];
                        let sp = [cc[0], y_wall, cc[2]];
                        let bid = if sp[0] >= 0.25 && sp[0] <= 1.75 { 0 } else { 1 };
                        ghosts.cells.push((
                            c,
                            IbmGhostInfo {
                                cell_center: cc,
                                image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                                normal: [0.0, 1.0, 0.0],
                                body_id: bid,
                                wall_velocity: [0.0; 3],
                            },
                        ));
                    }
                }
            }

            let (bc, area) = build_blowing_surface_cells(
                &*mesh,
                &mask,
                |p| (p[1] - y_wall, [0.0, 1.0, 0.0]),
                |sp, _| {
                    if sp[0] >= 0.25 && sp[0] <= 1.75 {
                        Some(0)
                    } else {
                        Some(1)
                    }
                },
            );
            (bc, area, comm.rank(), comm.size())
        };
        let n_bc = blow_cells.len();
        app.add_resource(ghosts);
        app.add_resource(blow_cells);
        (rank, size, local_area, n_bc)
    };

    // Verify global Gauss-projected area and area-scale reduction across ranks
    let (global_area, area_scale, ranks_with_blowing) = {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let g_area = comm.all_reduce_sum_f64(local_area);
        let scale = compute_blowing_area_scale(2.0 * 0.5, local_area, &comm);
        let active_ranks = comm.all_reduce_sum_f64(if local_blow_cells > 0 { 1.0 } else { 0.0 });
        (g_area, scale, active_ranks)
    };
    assert!(
        (global_area - 1.0).abs() < 1e-12,
        "global floor area {global_area} vs exact 1.0"
    );
    assert!(
        (area_scale - 1.0).abs() < 1e-12,
        "area_scale {area_scale} vs exact 1.0"
    );
    if size > 1 {
        assert!(
            ranks_with_blowing >= 2.0,
            "non-vacuity: expected blowing surface to span >= 2 ranks when np={size}, got {ranks_with_blowing}"
        );
    }

    // Advance 15 RK3 steps (45 substeps)
    for _ in 0..45 {
        app.run();
    }

    let bal = {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("state");
        let mask = reg.expect::<SolidMask>("mask");
        let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
        let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
        let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
        compute_cfd_mass_balance(
            &*mesh,
            &state,
            &mask,
            &gas,
            &field_res,
            &bc,
            Some(&*th),
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::full_domain(),
        )
    };

    // Sanity checks on every rank
    assert!(bal.m_fluid_kg > 0.0 && bal.m_fluid_kg.is_finite());
    assert!(bal.e_fluid_j > 0.0 && bal.e_fluid_j.is_finite());
    assert!(bal.mdot_blow_src_kgs > 0.1 && bal.edot_blow_src_w > 1e4);

    let invariants = [
        ("global_area", global_area),
        ("m_fluid_kg", bal.m_fluid_kg),
        ("e_fluid_j", bal.e_fluid_j),
        ("mdot_in_kgs", bal.mdot_in_kgs),
        ("mdot_out_kgs", bal.mdot_out_kgs),
        ("mdot_blow_src_kgs", bal.mdot_blow_src_kgs),
        ("edot_in_w", bal.edot_in_w),
        ("edot_out_w", bal.edot_out_w),
        ("edot_blow_src_w", bal.edot_blow_src_w),
    ];

    if rank == 0 {
        eprintln!(
            "BLOWING_MPI np={size} active_ranks={ranks_with_blowing:.0} area={global_area:.15e} m_fluid={:.15e} e_fluid={:.15e} mdot_in={:.15e} mdot_out={:.15e} mdot_blow={:.15e} edot_blow={:.15e}",
            bal.m_fluid_kg,
            bal.e_fluid_j,
            bal.mdot_in_kgs,
            bal.mdot_out_kgs,
            bal.mdot_blow_src_kgs,
            bal.edot_blow_src_w,
        );

        if let Ok(path) = std::env::var("BLOWING_MPI_WRITE_REF") {
            let mut text = String::new();
            for (k, v) in invariants {
                text.push_str(&format!("{k}={v:.17e}\n"));
            }
            std::fs::write(&path, text).expect("failed to write BLOWING_MPI_WRITE_REF");
        }

        if let Ok(path) = std::env::var("BLOWING_MPI_CHECK_REF") {
            let content =
                std::fs::read_to_string(&path).expect("failed to read BLOWING_MPI_CHECK_REF");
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
            eprintln!("BLOWING_MPI_INVARIANCE_PASS np={size} max_rel_err={max_rel:.3e}");
        }
    }

    drop(app);
    #[cfg(feature = "mpi_backend")]
    grass_mpi::finalize_mpi();
}
