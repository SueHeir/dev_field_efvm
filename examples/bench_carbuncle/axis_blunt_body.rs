//! **A blunt body on the axis**: does a false jet grow on the axis of symmetry?
//!
//! An ellipsoid of revolution, half as long as wide, in a hypersonic stream, on the axisymmetric mesh.
//! Inviscid, free-slip wall. The bow shock lies along the grid at the axis, where fluxes that resolve
//! contacts can become unstable: the front gets a dent and a jet of fast gas hits the nose.
//!
//! Known answers for the perfect gas, which hold at any resolution:
//! - the pressure on the axis never exceeds the stagnation pressure behind a normal shock (Rayleigh),
//! - the front is smooth, so it lies on a parabola of fourth order near the axis,
//! - the flow becomes steady.
//!
//! ```text
//! cargo run --release --example bench_carbuncle_axis -- --flux ausm --shock-aligned on --passages 10
//! ```
//!
//! `--muscl on` selects second order, `--gas equilibrium` air in chemical equilibrium, without the first
//! known answer.

use std::sync::Arc;

use field_core::{BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, StructuredMesh, UniformMeshConfig, Vec3};
use field_efvm_axisym::{
    AxisSymmetry, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin, AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::gasdynamics::{normal_shock_p_ratio, pitot_over_pinf};
use field_efvm_eos::{Eos, EosResource, EquilibriumAir, IdealGas};
use field_efvm_ibm::field_geom::{icosphere_mesh, TriangleMesh};
use field_efvm_ibm::{GhostCellIbmPluginFor, MeshBody, MeshIbmPlugin};
use field_efvm_solver::{
    EquilibriumAirPlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    ShockAlignedDissipationPlugin, SolverConfig, SolverState,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use field_efvm_verify::case_runner::arg;
use grass_app::prelude::*;

/// Half length and radius of the body, whose centre is the origin.
const LENGTH: f64 = 0.5;
const RADIUS: f64 = 1.0;
/// Ends of the domain along the axis, and its radius.
const ENDS: [f64; 2] = [-1.2, 0.4];
const WIDTH: f64 = 2.0;

type Mesh = AxisymmetricMesh;

fn main() {
    let number = |name: &str, default: &str| arg(name, default).parse::<f64>().unwrap_or_else(|_| panic!("{name}"));
    let mach = number("--mach", "10");
    let cells = number("--cells-per-r", "40") as usize;
    let passages = number("--passages", "10");
    let max_seconds = number("--max-seconds", "1800");
    let flux = arg("--flux", "ausm");
    let [second, damped] = ["--muscl", "--shock-aligned"].map(|name| arg(name, "off") == "on");
    let equilibrium = arg("--gas", "perfect") == "equilibrium";
    let csv = arg("--csv", "");

    // 1 kPa, 250 K.
    let (p1, t1) = (1e3, 250.0);
    let (eos, rho1): (Arc<dyn Eos>, f64) = if equilibrium {
        let air = EquilibriumAir::air();
        let rho = air.density_from_p_t_eq(p1, t1);
        (Arc::new(air), rho)
    } else {
        let air = IdealGas::air();
        let rho = p1 / (air.r_gas * t1);
        (Arc::new(air), rho)
    };
    let u1 = mach * (1.4 * p1 / rho1).sqrt();
    let stream = eos.prim_to_cons(&PrimVar::new(rho1, u1, 0.0, 0.0, p1, t1));
    let pitot = p1 * pitot_over_pinf(mach, 1.4);
    let half = 0.5 * p1 * (1.0 + normal_shock_p_ratio(mach, 1.4));
    let dx = RADIUS / cells as f64;

    let ball = icosphere_mesh([0.0; 3], RADIUS, 4);
    let squeezed: Vec<Vec3> = ball.vertices().iter().map(|&[x, y, z]| [x * LENGTH / RADIUS, y, z]).collect();
    let body = MeshBody::from_mesh(&TriangleMesh::new(squeezed, ball.indices().to_vec())).unwrap();

    let sides = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicInflow { rho: rho1, u: u1, v: 0.0, w: 0.0, p: p1 })
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall);
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(UniformMeshConfig {
            nx: ((ENDS[1] - ENDS[0]) / dx).round() as usize,
            ny: (WIDTH / dx).round() as usize,
            nz: 1,
            ng: 2,
            bounds_lo: [ENDS[0], 0.0, -0.5 * dx],
            bounds_hi: [ENDS[1], WIDTH, 0.5 * dx],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(AxisymStatePlugin::<Mesh>::new(move |_| stream));
    if equilibrium {
        app.add_plugins(EquilibriumAirPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
    }
    match (flux.as_str(), second) {
        ("ausm", false) => app.add_plugins(FluxPlugin::<Mesh>::ausm_plus_up(1.0)),
        ("ausm", true) => app.add_plugins(MusclPlugin::<Mesh>::ausm_plus_up(1.0)),
        ("hllc", false) => app.add_plugins(FluxPlugin::<Mesh>::hllc()),
        ("hllc", true) => app.add_plugins(MusclPlugin::<Mesh>::hllc()),
        ("rusanov", false) => app.add_plugins(FluxPlugin::<Mesh>::rusanov()),
        _ => panic!("--flux is ausm, hllc or rusanov, the last without --muscl"),
    };
    if damped {
        app.add_plugins(ShockAlignedDissipationPlugin::<Mesh>::default());
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<Mesh>::new(sides))
        .add_plugins(AxisymmetricSolverPlugin::<Mesh>::new(SolverConfig { cfl: 0.4, viscous: false, fixed_dt: None }))
        .add_plugins(GhostCellIbmPluginFor::<Mesh>::new().with_slip())
        .add_plugins(MeshIbmPlugin::<Mesh>::new(body, stream));
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    let passage = (ENDS[1] - ENDS[0]) / u1;
    let clock = std::time::Instant::now();
    let mut samples: Vec<[f64; 5]> = Vec::new();
    println!("# passage, nose pressure, largest pressure on the axis (over Rayleigh's), gas speed halfway to the nose (over u1), dent [cells]");
    let mut finite = true;
    while finite && (samples.len() as f64) < 10.0 * passages && clock.elapsed().as_secs_f64() < max_seconds {
        let next = 0.1 * passage * (samples.len() + 1) as f64;
        while app.get_resource_ref::<SolverState>().unwrap().time < next {
            app.run();
            let u = axis_state(&app, 0);
            finite = u.0.iter().all(|q| q.p.is_finite() && q.rho > 0.0);
            if !finite {
                println!("# the flow is lost");
                break;
            }
        }
        let t = app.get_resource_ref::<SolverState>().unwrap().time / passage;
        let (axis, x) = axis_state(&app, 0);
        let wall = axis.len() - 1;
        let fronts: Vec<[f64; 2]> = (0..cells / 2)
            .filter_map(|j| {
                let (row, x) = axis_state(&app, j);
                let i = row.iter().position(|q| q.p > half).filter(|&i| i > 0)?;
                let part = (half - row[i - 1].p) / (row[i].p - row[i - 1].p);
                Some([(j as f64 + 0.5) * dx, x[i - 1] + part * (x[i] - x[i - 1])])
            })
            .collect();
        let middle = fronts.first().map_or(0.0, |f| 0.5 * (f[1] + x[wall]));
        let at = x.iter().position(|&x| x > middle).unwrap_or(wall);
        let most = axis.iter().map(|q| q.p).fold(0.0, f64::max);
        let sample = [t, axis[wall].p / pitot, most / pitot, axis[at].u / u1, dent(&fronts) / dx];
        if samples.len() % 5 == 4 {
            println!("{:5.1} {:8.4} {:8.4} {:8.4} {:8.3}", sample[0], sample[1], sample[2], sample[3], sample[4]);
        }
        samples.push(sample);
    }
    if !csv.is_empty() {
        let rows: Vec<String> = samples.iter().map(|s| s.map(|v| format!("{v:.6e}")).join(",")).collect();
        std::fs::write(&csv, format!("passage,nose,axis_max,speed,dent\n{}\n", rows.join("\n"))).expect("--csv");
    }
    let settled = &samples[samples.len().saturating_sub(20)..];
    let range = |k: usize| settled.iter().map(|s| s[k]).fold([f64::INFINITY, f64::NEG_INFINITY], |r, v| [r[0].min(v), r[1].max(v)]);
    let [nose, most, speed, dent] = [1, 2, 3, 4].map(range);
    let late = samples.iter().filter(|s| s[0] > 2.0).map(|s| s[2]).fold(0.0, f64::max);
    println!(
        "AXIS_RESULT: flux={flux} muscl={second} damped={damped} equilibrium={equilibrium} mach={mach} cells={cells} \
         passages={:.1} finite={finite} nose={:.4}..{:.4} axis_max={:.4}..{:.4} axis_max_after_2={late:.4} \
         speed={:.4}..{:.4} dent={:.3} wall_s={:.0}",
        samples.last().map_or(0.0, |s| s[0]), nose[0], nose[1], most[0], most[1], speed[0], speed[1], dent[1],
        clock.elapsed().as_secs_f64(),
    );
}

/// The gas in row `j` from the inflow to the body, and the places of the cells along the axis.
fn axis_state(app: &App, j: usize) -> (Vec<PrimVar>, Vec<f64>) {
    let mesh = app.get_resource_ref::<Mesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let eos = app.get_resource_ref::<EosResource>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    (0..mesh.dims()[0])
        .map(|i| mesh.idx(i, j, 0))
        .take_while(|&c| !mask.solid[c])
        .map(|c| (eos.0.cons_to_prim(&state.u[c]), mesh.cell_centroid(c)[0]))
        .unzip()
}

/// Largest distance of the front from `x = a + b r² + c r⁴`, fitted to it by least squares.
fn dent(fronts: &[[f64; 2]]) -> f64 {
    let basis = |r: f64| [1.0, r * r, r.powi(4)];
    let mut m = [[0.0; 4]; 3];
    for &[r, x] in fronts {
        let b = basis(r);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += b[i] * b[j];
            }
            m[i][3] += b[i] * x;
        }
    }
    for i in 0..3 {
        let pivot = m[i];
        for (k, row) in m.iter_mut().enumerate() {
            if k != i {
                let f = row[i] / pivot[i];
                row.iter_mut().zip(pivot).for_each(|(a, p)| *a -= f * p);
            }
        }
    }
    let fit: [f64; 3] = std::array::from_fn(|i| m[i][3] / m[i][i]);
    fronts.iter().map(|&[r, x]| (x - basis(r).iter().zip(fit).map(|(b, f)| b * f).sum::<f64>()).abs()).fold(0.0, f64::max)
}
