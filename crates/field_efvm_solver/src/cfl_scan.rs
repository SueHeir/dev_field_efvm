//! The reduction shared by the CFL systems.

use field_core::Vec3;
use field_efvm_eos::Eos;
use field_efvm_state::ConsVar;
use grass_mpi::CommBackend;

/// The largest CFL rate over owned cells, and the first fluid cell without one.
#[derive(Default)]
pub struct CflScan {
    lambda_max: f64,
    unusable: Option<(Vec3, ConsVar)>,
}

impl CflScan {
    /// Include one owned cell with sound speed `a` and CFL rate `lambda`.
    ///
    /// A fluid cell is unusable unless its density and sound speed are positive
    /// and its rate is finite; the sound speed is real and positive only for a
    /// positive pressure. A solid cell holds a mirror state and is never unusable.
    #[inline]
    pub fn add(
        &mut self,
        u: &ConsVar,
        a: f64,
        lambda: f64,
        solid: bool,
        at: impl FnOnce() -> Vec3,
    ) {
        if u.rho > 0.0 && a > 0.0 && lambda.is_finite() {
            self.lambda_max = self.lambda_max.max(lambda);
        } else if !solid && self.unusable.is_none() {
            self.unusable = Some((at(), *u));
        }
    }

    /// The time step `cfl / lambda_max` over all ranks.
    ///
    /// # Panics
    /// On every rank, if any rank found an unusable fluid cell or no rank found a
    /// usable cell.
    pub fn time_step(self, cfl: f64, eos: &dyn Eos, comm: &dyn CommBackend) -> f64 {
        // A negative step cannot win a `min` by accident, so it carries the failure
        // to every rank in the reduction the step needs anyway.
        let local = match self.unusable {
            Some(_) => -1.0,
            None if self.lambda_max > 0.0 => cfl / self.lambda_max,
            None => f64::INFINITY,
        };
        let dt = comm.all_reduce_min_f64(local);
        if let Some((x, u)) = self.unusable {
            panic!(
                "no CFL time step: the fluid cell at x = {x:?} on rank {} has a non-finite or \
                 non-positive state (rho = {:e}, p = {:e}, {u:?})",
                comm.rank(),
                u.rho,
                eos.pressure(&u),
            );
        }
        assert!(
            dt >= 0.0,
            "no CFL time step: another rank owns a fluid cell with a non-finite or non-positive state",
        );
        assert!(
            dt.is_finite(),
            "no CFL time step: no owned cell on any rank has a wave speed"
        );
        dt
    }
}
