//! The GRASS plugin: refresh [`SurfaceLoads`] every `Output` phase so any other
//! plugin can read it as a resource.
//!
//! Everything is a plugin in GRASS, and this one deliberately owns nothing but
//! the measurement: the wall discretisation arrives as a [`WallStations`]
//! resource, which a geometry plugin (or the case itself) fills. That is what
//! lets the same probe serve a domain-boundary wall and an immersed body.
//!
//! **Viscosity has one source of truth.** The system reads the solver's
//! `Res<Viscosity>` and uses that, not the copy inside [`ProbeConfig`], so a
//! probe can never silently report `τ_w` from a different `μ` than the solver
//! integrated with. The `ProbeConfig` copy is for the standalone
//! [`probe_surface`](crate::probe_surface) API, which has no app to ask.

use field_efvm_eos::{EosResource, Viscosity};
use field_efvm_ibm::SeamFill;
use field_efvm_state::{CfdState, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Local, Res, ResMut};
use std::marker::PhantomData;

use crate::{probe_surface, MeshSampler, ProbeConfig, SurfaceLoads, WallStations};

/// `Output`: measure the wall and publish [`SurfaceLoads`].
///
/// Refreshes the halo cells first: after `Update` they are one stage old, and a
/// station near a rank seam samples them.
#[allow(clippy::too_many_arguments)]
pub fn surface_load_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    visc: Res<Viscosity>,
    stations: Res<WallStations>,
    cfg: Res<ProbeConfig>,
    mut fill: Local<SeamFill>,
    mut out: ResMut<SurfaceLoads>,
) {
    {
        let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
        fill.fill(&*mesh, &mut *state, &*comm.0);
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask = reg.get::<SolidMask>();
    let sampler = MeshSampler {
        mesh: &*mesh,
        state: &state,
        mask: mask.as_deref(),
        eos: &*eos.0,
    };
    let mut effective = cfg.clone();
    effective.viscosity = *visc;
    *out = probe_surface(&stations, &sampler, &effective);
}

/// Installs the surface-load probe.
///
/// Requires a `WallStations` resource. Pass one to [`with_stations`]
/// (static wall) or let a geometry plugin add and refresh it (moving wall).
pub struct SurfaceLoadProbePlugin<M: StructuredMesh = UniformMesh> {
    config: ProbeConfig,
    stations: Option<WallStations>,
    _m: PhantomData<M>,
}

impl<M: StructuredMesh> SurfaceLoadProbePlugin<M> {
    pub fn new(config: ProbeConfig) -> Self {
        SurfaceLoadProbePlugin { config, stations: None, _m: PhantomData }
    }
    /// Install a fixed wall discretisation along with the probe.
    pub fn with_stations(mut self, stations: WallStations) -> Self {
        self.stations = Some(stations);
        self
    }
}

impl<M: StructuredMesh> Plugin for SurfaceLoadProbePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config.clone());
        if let Some(s) = &self.stations {
            app.add_resource(s.clone());
        }
        app.add_resource(SurfaceLoads::default());
        app.add_update_system(surface_load_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["surface_loads"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}
