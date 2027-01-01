//! The GRASS plugin: refresh [`ErosionField`] and accumulate [`CraterDepth`]
//! every `Output` phase from the probe's `SurfaceLoads`.
//!
//! `Output` runs once per Runge–Kutta stage. The erosion field follows every
//! stage; the crater grows only when a step completes, by that step's `dt`.
//!
//! **Ordering.** Both this and `field_efvm_surface`'s probe run in `MeshScheduleSet::
//! Output`, and systems within a set run in registration order, so
//! `SurfaceLoadProbePlugin` must be added to the app **before** `ErosionPlugin`:
//! the other way round, the erosion would follow the loads of the stage before.
//! `ErosionPlugin` panics if there is no [`SurfaceLoads`] resource yet when it is added.

use field_efvm_solver::{LocalTimeStepActive, RkStage, SolverState};
use field_efvm_surface::SurfaceLoads;
use field_core::MeshScheduleSet;
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::{erode, CraterDepth, ErosionField, ErosionLaw, Regolith};

/// `Output`: evaluate the erosion law on the current surface loads and, when a
/// step has just completed, add that step's recession.
///
/// # Panics
/// Under local time stepping, where `dt` is not a physical time.
pub fn erosion_system(
    loads: Res<SurfaceLoads>,
    law: Res<ErosionLaw>,
    regolith: Res<Regolith>,
    solver: Res<SolverState>,
    local_steps: Option<Res<LocalTimeStepActive>>,
    mut field: ResMut<ErosionField>,
    mut crater: ResMut<CraterDepth>,
) {
    *field = erode(&loads, &law, &regolith);
    let step_completed = solver.rk_stage == RkStage::First && solver.step > 0;
    if !step_completed {
        return;
    }
    assert!(
        !local_steps.is_some_and(|l| l.0),
        "ErosionPlugin needs a physical time step, but local time stepping is active: each cell \
         advances by its own dt, so crater depth has no meaning. Converge the flow first, then \
         erode with local time stepping off, or evaluate `erode` once on the steady loads.",
    );
    crater.accumulate(&field, solver.dt);
}

/// Installs the excess-shear erosion post-processor.
///
/// [`CraterDepth`] is not part of a flow checkpoint: a restarted app starts a new
/// crater at the restart time, to be added to the saved one.
///
/// # Panics
/// When it is added, if `SurfaceLoadProbePlugin` was not added before.
pub struct ErosionPlugin {
    pub law: ErosionLaw,
    pub regolith: Regolith,
}

impl ErosionPlugin {
    pub fn new(law: ErosionLaw, regolith: Regolith) -> Self {
        ErosionPlugin { law, regolith }
    }
}

impl Plugin for ErosionPlugin {
    fn build(&self, app: &mut App) {
        assert!(
            app.get_resource_ref::<SurfaceLoads>().is_some(),
            "add SurfaceLoadProbePlugin before ErosionPlugin: both run in Output in the order in \
             which they are added, and the erosion needs the loads of the same stage",
        );
        app.add_resource(self.law);
        app.add_resource(self.regolith);
        app.add_resource(ErosionField::default());
        app.add_resource(CraterDepth::default());
        app.add_update_system(erosion_system, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["erosion"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["surface_loads"]
    }
}
