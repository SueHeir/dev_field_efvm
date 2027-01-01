//! The GRASS plugin: refresh [`SurfaceLoads`] every `Output` phase so any other
//! plugin can read it as a resource.
//!
//! Everything is a plugin in GRASS, and this one deliberately owns nothing but
//! the measurement: the wall discretisation arrives as a [`WallStations`]
//! resource, which a geometry plugin (or the case itself) fills. That is what
//! lets the same probe serve a domain-boundary wall and an immersed body.
//!
//! **Transport has one source of truth.** Viscosity, Prandtl number and specific heat come
//! from the resources that the Cartesian viscous operator
//! (`field_efvm_solver::viscous_system`) reads, in its order of preference, so the probe
//! cannot report the shear or the heating of another gas than the flow. The copies in
//! [`ProbeConfig`] are for the standalone [`probe_surface`](crate::probe_surface) API,
//! which has no app to ask; this plugin ignores them. The flow state is always read with
//! the installed [`EosResource`].

use field_efvm_eos::{Eos, EosResource, IdealGas, Prandtl, TransportModel, Viscosity};
use field_efvm_ibm::SeamFill;
use field_efvm_state::{CfdState, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh, Vec3};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Local, Res, ResMut};
use std::marker::PhantomData;
use std::sync::Arc;

use crate::probe::probe_surface_with_transport;
use crate::{FlowSampler, MeshSampler, ProbeConfig, SurfaceLoads, ThermalModel, WallStations};

/// The transport that [`surface_load_system`] uses. [`SurfaceLoadProbePlugin`] installs it
/// and refreshes it before every `Output`.
#[derive(Debug, Clone, Copy)]
pub struct ProbeTransport {
    model: TransportModel,
    /// The concrete gas, which the viscous operator prefers to the [`EosResource`].
    gas: Option<IdealGas>,
}

/// Mesh coordinates of a physical point, for the meshes where the two differ. Installed by
/// [`SurfaceLoadProbePlugin::with_mesh_coordinates`].
#[derive(Clone)]
pub struct MeshCoordinates(Arc<dyn Fn(Vec3) -> Vec3 + Send + Sync>);

/// `PostUpdate`: resolve the transport as the viscous operator does.
///
/// A system of its own because of the scheduler's limit of ten parameters, and in an
/// earlier set on purpose: an `.after(..)` inside `Output` would move the probe behind the
/// systems without constraints there, such as the erosion law, which would then read the
/// loads of the step before.
fn resolve_transport(
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    gas: Option<Res<IdealGas>>,
    mut resolved: ResMut<ProbeTransport>,
) {
    resolved.model = transport.as_deref().copied().unwrap_or_else(|| {
        TransportModel::from_resources(*visc, prandtl.as_deref().copied().unwrap_or_default())
    });
    resolved.gas = gas.as_deref().copied();
}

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
    transport: Res<ProbeTransport>,
    stations: Res<WallStations>,
    cfg: Res<ProbeConfig>,
    coordinates: Option<Res<MeshCoordinates>>,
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
    let sampler = |p: Vec3| sampler.sample(coordinates.as_ref().map_or(p, |to_mesh| (to_mesh.0)(p)));
    let gas: &dyn Eos = transport.gas.as_ref().map_or(&*eos.0, |gas| gas);
    *out = probe_surface_with_transport(&stations, &sampler, &cfg, |t| {
        let mut cp = gas.cp(t);
        if cp == IdealGas::air().cp_const() {
            // The same number, rounded as the standalone API has it.
            cp = ThermalModel::air().cp;
        }
        transport.model.eval(t, cp)
    });
}

/// Installs the surface-load probe.
///
/// Requires a `WallStations` resource. Pass one to [`with_stations`]
/// (static wall) or let a geometry plugin add and refresh it (moving wall).
pub struct SurfaceLoadProbePlugin<M: StructuredMesh = UniformMesh> {
    config: ProbeConfig,
    stations: Option<WallStations>,
    coordinates: Option<MeshCoordinates>,
    _m: PhantomData<M>,
}

impl<M: StructuredMesh> SurfaceLoadProbePlugin<M> {
    pub fn new(config: ProbeConfig) -> Self {
        SurfaceLoadProbePlugin { config, stations: None, coordinates: None, _m: PhantomData }
    }
    /// Install a fixed wall discretisation along with the probe.
    pub fn with_stations(mut self, stations: WallStations) -> Self {
        self.stations = Some(stations);
        self
    }
    /// For stations at physical positions on a mesh with coordinates of its own, such as those of
    /// [`stations_from_mapped_boundary`](crate::stations_from_mapped_boundary): `to_mesh` gives
    /// the mesh coordinates of a physical point. On a cone mesh of `field_efvm_axisym` that is
    /// `[z, r - shear * z, theta]`.
    pub fn with_mesh_coordinates(
        mut self,
        to_mesh: impl Fn(Vec3) -> Vec3 + Send + Sync + 'static,
    ) -> Self {
        self.coordinates = Some(MeshCoordinates(Arc::new(to_mesh)));
        self
    }
}

impl<M: StructuredMesh> Plugin for SurfaceLoadProbePlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config.clone());
        if let Some(s) = &self.stations {
            app.add_resource(s.clone());
        }
        if let Some(c) = &self.coordinates {
            app.add_resource(c.clone());
        }
        app.add_resource(SurfaceLoads::default());
        app.add_resource(ProbeTransport { model: TransportModel::sutherland_air(), gas: None });
        app.add_update_system(resolve_transport, MeshScheduleSet::PostUpdate);
        app.add_update_system(surface_load_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["surface_loads"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{probe_surface, SurfaceLoad, WallStation};
    use field_core::{FieldData, FvMesh, UniformMeshConfig};
    use field_efvm_eos::{SutherlandParams, ThermallyPerfectGas};
    use field_efvm_state::PrimVar;
    use grass_mpi::SingleProcessComm;

    const TW: f64 = 320.0;
    const DU: f64 = 8.0;
    const DT: f64 = 32.0;
    const GAS: IdealGas = IdealGas { gamma: 1.5, r_gas: 256.0 };

    /// What a system registered after the probe sees in the same `Output`.
    #[derive(Default)]
    struct Seen(usize);

    fn consumer(loads: Res<SurfaceLoads>, mut seen: ResMut<Seen>) {
        seen.0 = loads.loads.len();
    }

    /// The load of the plugin, and of the standalone API with air, on a linear shear and a
    /// linear temperature next to a wall at `TW`.
    fn measure(
        eos: impl Eos + Clone + 'static,
        visc: Viscosity,
        install: impl FnOnce(&mut App),
    ) -> (SurfaceLoad, SurfaceLoad) {
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0; 3],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let mut state = CfdState::default();
        state.resize(mesh.n_cells_total());
        for (i, u) in state.u.iter_mut().enumerate() {
            let y = mesh.cell_centroid(i)[1];
            let t = TW + DT * y;
            *u = eos.prim_to_cons(&PrimVar::new(1.0, DU * y, 0.0, 0.0, eos.r_gas() * t, t));
        }
        let wall = WallStation::new(0, [0.5, 0.0, 0.5], [0.0, 1.0, 0.0], 1.0);
        let wall = WallStations::new(vec![wall.with_wall_temperature(TW)]);
        let cfg = ProbeConfig::first_order(0.125, visc);
        let sampler = MeshSampler { mesh: &mesh, state: &state, mask: None, eos: &eos };
        let direct = probe_surface(&wall, &sampler, &cfg).loads.remove(0);
        let mut reg = FieldRegistry::new();
        reg.register(state);
        let mut app = App::new();
        app.add_resource(mesh);
        app.add_resource(reg);
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(EosResource(Arc::new(eos)));
        app.add_resource(visc);
        app.add_resource(Seen::default());
        install(&mut app);
        // The values of the config must not matter.
        let other = ThermalModel { cp: 1.0, prandtl: 3.0 };
        let cfg = ProbeConfig { viscosity: Viscosity::Constant(1.0), ..cfg }.with_thermal(other);
        SurfaceLoadProbePlugin::<UniformMesh>::new(cfg).with_stations(wall).build(&mut app);
        app.add_update_system(consumer, MeshScheduleSet::Output);
        app.prepare();
        app.run();
        assert_eq!(app.get_resource_ref::<Seen>().unwrap().0, 1, "the loads of this step");
        let loads = app.get_resource_ref::<SurfaceLoads>().unwrap();
        (loads.loads[0], direct)
    }

    fn check(load: SurfaceLoad, mu: f64, k: f64) {
        let heat = load.heat_flux.unwrap();
        assert!((load.shear[0] / (mu * DU) - 1.0).abs() < 1e-12, "shear {load:?}, mu {mu}");
        assert!((heat / (k * DT) - 1.0).abs() < 1e-12, "heat flux {load:?}, k {k}");
    }

    #[test]
    fn plugin_prefers_transport_model() {
        let model =
            TransportModel::sutherland(SutherlandParams::new(3e-5, 280.0, 90.0), Prandtl(0.61));
        let (load, _) = measure(GAS, Viscosity::Constant(2e-5), |app| {
            app.add_resource(GAS);
            app.add_resource(model);
            app.add_resource(Prandtl(0.9));
        });
        let (mu, k) = model.eval(TW, GAS.cp(TW));
        check(load, mu, k);
    }

    #[test]
    fn plugin_uses_the_cp_of_the_gas_and_the_prandtl_resource() {
        let cp = GAS.cp(TW);
        let visc = Viscosity::Constant(2e-5);
        check(measure(GAS, visc, |_| {}).0, 2e-5, 2e-5 * cp / 0.72);
        let (load, _) = measure(GAS, visc, |app| {
            app.add_resource(Prandtl(0.8));
        });
        check(load, 2e-5, 2e-5 * cp / 0.8);
    }

    /// The temperature comes from the installed equation of state, also if another ideal gas
    /// is registered. Its cp comes from that gas, because the viscous operator prefers it.
    #[test]
    fn plugin_reads_the_flow_with_the_installed_eos() {
        let eos = ThermallyPerfectGas::air();
        let visc = Viscosity::Sutherland;
        let mu = visc.mu(TW);
        check(measure(eos.clone(), visc, |_| {}).0, mu, mu * eos.cp(TW) / 0.72);
        let (load, _) = measure(eos.clone(), visc, |app| {
            app.add_resource(GAS);
        });
        let t = TW + DT * 0.125;
        assert!((load.temperature / t - 1.0).abs() < 1e-12, "{} K, not {t} K", load.temperature);
        check(load, mu, mu * GAS.cp(TW) / 0.72);
    }

    #[test]
    fn ideal_air_matches_the_standalone_api_bit_for_bit() {
        let air = IdealGas::air();
        for visc in [Viscosity::Constant(2e-5), Viscosity::Constant(3.7e-5), Viscosity::Sutherland] {
            // `IdealGasPlugin` registers both; an app built by hand may not.
            for with_resources in [false, true] {
                let (load, direct) = measure(air, visc, |app| {
                    if with_resources {
                        app.add_resource(air);
                        app.add_resource(Prandtl::default());
                    }
                });
                assert_eq!(load.shear.map(f64::to_bits), direct.shear.map(f64::to_bits));
                assert_eq!(
                    load.heat_flux.map(f64::to_bits),
                    direct.heat_flux.map(f64::to_bits),
                    "{visc:?}"
                );
            }
        }
    }

    #[test]
    fn standalone_api_keeps_an_explicit_thermal_model() {
        let thermal = ThermalModel { cp: 890.0, prandtl: 0.65 };
        let cfg = ProbeConfig::first_order(0.125, Viscosity::Constant(2e-5)).with_thermal(thermal);
        let wall = WallStation::new(0, [0.0; 3], [0.0, 1.0, 0.0], 1.0).with_wall_temperature(TW);
        let field = |p: [f64; 3]| Some(PrimVar::new(1.0, DU * p[1], 0.0, 0.0, 1e5, TW + DT * p[1]));
        let load = crate::probe_station(&wall, &field, &cfg).unwrap();
        assert_eq!(load.shear[0].to_bits(), (2e-5 * DU).to_bits());
        let heat = 2e-5 * 890.0 / 0.65 * DT;
        assert_eq!(load.heat_flux.unwrap().to_bits(), heat.to_bits());
    }
}
