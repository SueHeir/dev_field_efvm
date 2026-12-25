//! The nonequilibrium CFL step stops on a non-finite cell instead of skipping it.

use field_efvm_noneq::axisym_mesh::SphereMeshConfig;
use field_efvm_noneq::axisym_solver::{NoneqAxisymConfig, NoneqAxisymSolver, NoneqLimiter};
use field_efvm_noneq::flow_state::NoneqConsVar;
use field_efvm_noneq::flux::NoneqFluxKind;
use field_efvm_noneq::kinetics::NoneqAir5Config;
use grass_mpi::{CommResource, SingleProcessComm};

#[test]
#[should_panic(expected = "CFL time step")]
fn cfl_step_rejects_a_non_finite_cell() {
    let mole_fractions = [0.79, 0.21, 0.0, 0.0, 0.0];
    let config = NoneqAxisymConfig {
        mesh: SphereMeshConfig::new(0.007, 8, 8),
        thermo_kinetics: NoneqAir5Config::default(),
        flux: NoneqFluxKind::Rusanov,
        limiter: NoneqLimiter::Minmod,
        cfl: 0.4,
        enable_sources: false,
        freestream: NoneqConsVar::from_rho_u_t_mole_fractions(
            0.05714,
            3490.0,
            293.0,
            mole_fractions,
        ),
        t_inf: 293.0,
    };
    let comm = CommResource(Box::new(SingleProcessComm::new()));
    let mut solver = NoneqAxisymSolver::new(config, 0, 1);
    let dt = solver.compute_cfl_dt(&comm);
    assert!(dt.is_finite() && dt > 0.0, "dt = {dt}");
    let cell = solver.mesh.soa_idx(3, 3);
    solver.state.rho_u[cell] = f64::NAN;
    solver.compute_cfl_dt(&comm);
}
