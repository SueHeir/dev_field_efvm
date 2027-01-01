#![cfg(feature = "mpi_backend")]

use std::process::Command;

use field_efvm_noneq::axisym_solver::{FallbackCell, FallbackStats};
use field_efvm_noneq::integrator::{advance_adaptive, BathState, IntegratorKind, StepError};
use field_efvm_noneq::kinetics::NoneqAir5Config;
use grass_mpi::{finalize_mpi, get_mpi_world, CommResource, MpiCommBackend, SingleProcessComm};

fn run(comm: &CommResource, owner: i32, fail: bool) -> Vec<FallbackStats> {
    let mut stats = FallbackStats::default();
    let mut history = Vec::new();
    for step in 1..=5 {
        stats.begin_step();
        if comm.rank() == owner && step == 2 {
            let mut bath = BathState::from_rho_t_tv([0.75, 0.25, 0.0, 0.0, 0.0], 300.0, 300.0);
            if fail {
                bath.rho_e = f64::NAN;
                bath.rho_ev = f64::NAN;
            }
            let result = advance_adaptive(
                &mut bath,
                1.0,
                &NoneqAir5Config::default(),
                IntegratorKind::PointImplicitEuler,
                1e-4,
                1e-12,
                3,
            );
            if fail {
                assert_eq!(result.unwrap_err(), StepError::NegativeState);
            }
            // Both stages hit the same cell: count it once, but sum both mass changes.
            let mut cell = FallbackCell::default();
            stats.record(&mut cell, result, 0.875, bath.density(), 0.5);
            stats.record(&mut cell, result, 1.0625, bath.density(), 0.5);
        }
        stats.finish_step(comm, step);
        assert_eq!(stats.failed, usize::from(step == 2 && fail));
        assert_eq!(stats.unfinished, usize::from(step == 2 && !fail));
        assert_eq!(stats.mass_added, if step == 2 { 0.03125 } else { 0.0 });
        assert_eq!(stats.last_bad_step, if step >= 2 { 2 } else { 0 });
        history.push(stats);
    }
    history
}

#[test]
fn fallback_ranks() {
    const CHILD: &str = "NONEQ_FALLBACK_RANK_CHILD";
    if std::env::var_os(CHILD).is_some() {
        let comm = CommResource(Box::new(MpiCommBackend::new(get_mpi_world())));
        println!("rank-test size={}", comm.size());
        let serial = CommResource(Box::new(SingleProcessComm::new()));
        for fail in [false, true] {
            let reference = run(&serial, 0, fail);
            for owner in [0, comm.size() - 1] {
                assert_eq!(run(&comm, owner, fail), reference);
            }
        }
        println!("rank {} finished step 5", comm.rank());
        drop(comm);
        finalize_mpi();
        return;
    }
    for n in [2, 4] {
        let output = Command::new("mpirun")
            .args(["--timeout", "60", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .arg("--nocapture")
            .env(CHILD, "1")
            .output()
            .expect("mpirun required");
        let stdout = String::from_utf8_lossy(&output.stdout);
        print!("{stdout}");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let sizes: Vec<_> = stdout
            .lines()
            .filter(|l| l.starts_with("rank-test size="))
            .collect();
        assert_eq!(sizes, vec![format!("rank-test size={n}"); n]);
        for rank in 0..n {
            assert!(stdout.contains(&format!("rank {rank} finished step 5")));
        }
    }
}
