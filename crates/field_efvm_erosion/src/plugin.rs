//! The GRASS plugin: refresh [`ErosionField`] and accumulate [`CraterDepth`]
//! every `Output` phase from the probe's `SurfaceLoads`.
//!
//! **Ordering.** Both this and `field_efvm_surface`'s probe run in `MeshScheduleSet::
//! Output`, and systems within a set run in registration order, so
//! `SurfaceLoadProbePlugin` must be added to the app **before** `ErosionPlugin`.
//! Added the other way round, the erosion field lags the flow by one step — not
//! wrong, but not what you asked for. The plugin states this in `requires()` so
//! a missing probe is a build error rather than a silent empty field.

use field_efvm_solver::SolverState;
use field_efvm_surface::SurfaceLoads;
use field_core::MeshScheduleSet;
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::{erode, CraterDepth, ErosionField, ErosionLaw, Regolith};

/// `Output`: evaluate the erosion law on the current surface loads and add this
/// step's recession.
pub fn erosion_system(
    loads: Res<SurfaceLoads>,
    law: Res<ErosionLaw>,
    regolith: Res<Regolith>,
    solver: Res<SolverState>,
    mut field: ResMut<ErosionField>,
    mut crater: ResMut<CraterDepth>,
) {
    *field = erode(&loads, &law, &regolith);
    crater.accumulate(&field, solver.dt);
}

/// Installs the excess-shear erosion post-processor.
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
