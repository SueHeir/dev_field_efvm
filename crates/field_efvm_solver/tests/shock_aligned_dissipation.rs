//! The extra dissipation along strong shocks: it keeps a shock flat that lies along the grid, and does
//! nothing elsewhere.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::{gasdynamics::MovingShock, Eos, IdealGas};
use field_efvm_riemann::Hllc;
use field_efvm_solver::{
    CfdStatePlugin, FastFluxPlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, ReconstructVars,
    ReconstructionConfig, ShockAlignedDissipation, ShockAlignedDissipationPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Scheme {
    Hllc,
    Ausm,
    Fast,
    Muscl,
    Primitive,
}

fn app(
    cells: [usize; 3],
    bcs: BoundaryRegistry,
    scheme: Scheme,
    damped: bool,
    init: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static,
) -> App {
    let [nx, ny, nz] = cells;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx,
            ny,
            nz,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: cells.map(|n| n as f64),
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(init))
    .add_plugins(IdealGasPlugin)
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs));
    let muscl = MusclPlugin::<UniformMesh>::hllc;
    match scheme {
        Scheme::Hllc => app.add_plugins(FluxPlugin::<UniformMesh>::hllc()),
        Scheme::Ausm => app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(1.0)),
        Scheme::Fast => app.add_plugins(FastFluxPlugin::new(Hllc)),
        Scheme::Muscl => app.add_plugins(muscl().with_reconstruction(ReconstructionConfig::unlimited())),
        Scheme::Primitive => app.add_plugins(
            muscl().with_reconstruction(ReconstructionConfig { vars: ReconstructVars::Primitive, ..Default::default() }),
        ),
    };
    if damped {
        app.add_plugins(ShockAlignedDissipationPlugin::<UniformMesh>::default());
    }
    app.add_plugins(IntegratorPlugin::rk3()).add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: None,
        viscous: false,
    }));
    app.prepare();
    app
}

fn run(app: &mut App, steps: usize) {
    for _ in 0..3 * steps {
        app.run();
    }
}

/// The states of all cells of the domain, x fastest.
fn field(app: &App) -> Vec<ConsVar> {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let [ni, nj, nk] = mesh.dims();
    (0..ni * nj * nk).map(|n| state.u[mesh.idx(n % ni, n / ni % nj, n / ni / nj)]).collect()
}

/// A number between -1 and 1 that looks random.
fn noise(x: Vec3) -> f64 {
    let s = (x[0] * 12.9898 + x[1] * 78.233 + x[2] * 37.719).sin() * 43758.5453;
    2.0 * (s - s.floor()) - 1.0
}

const LENGTH: usize = 320;

/// The pressure differences along a shock of Mach 6, over its pressure jump, after it ran most of the
/// duct of [`LENGTH`] cells along `axis` into gas with a noise of 1e-3.
fn roughness(scheme: Scheme, damped: bool, axis: usize, down: bool, cells: [usize; 3]) -> f64 {
    let air = IdealGas::air();
    let s = MovingShock::into_still_gas(6.0, 1.4, 1.4, 1.0);
    let sign = if down { -1.0 } else { 1.0 };
    let mut speed = [0.0; 3];
    speed[axis] = sign * s.u2;
    let init = move |x: Vec3| {
        let run = if down { LENGTH as f64 - x[axis] } else { x[axis] };
        let p = if run < 5.0 { s.p2 } else { s.p1 };
        if run < 5.0 {
            air.prim_to_cons(&PrimVar::new(s.rho2, speed[0], speed[1], speed[2], p, p / (s.rho2 * air.r_gas)))
        } else {
            let rho = s.rho1 * (1.0 + 1e-3 * noise(x));
            air.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, p / (rho * air.r_gas)))
        }
    };
    let sides = [
        [BoundarySide::XLo, BoundarySide::XHi],
        [BoundarySide::YLo, BoundarySide::YHi],
        [BoundarySide::ZLo, BoundarySide::ZHi],
    ][axis];
    let inflow = SupersonicInflow { rho: s.rho2, u: speed[0], v: speed[1], w: speed[2], p: s.p2 };
    let bcs = (0..3)
        .filter(|&a| a != axis)
        .fold(BoundaryRegistry::default(), |b, a| b.with_axis(a, SlipWall))
        .with(sides[usize::from(down)], inflow)
        .with(sides[usize::from(!down)], SupersonicOutflow);
    let mut app = app(cells, bcs, scheme, damped, init);
    run(&mut app, 950);
    let u = field(&app);
    let [ni, nj, _] = cells;
    let mut range = vec![[f64::INFINITY, f64::NEG_INFINITY]; LENGTH];
    for (n, u) in u.iter().enumerate() {
        let along = [n % ni, n / ni % nj, n / ni / nj][axis];
        let p = air.pressure(u);
        range[along] = [range[along][0].min(p), range[along][1].max(p)];
    }
    let half = 0.5 * (s.p1 + s.p2);
    assert!(range.iter().any(|r| r[1] > half) && range.iter().any(|r| r[0] < half), "the shock left the duct");
    range.iter().map(|r| r[1] - r[0]).fold(0.0, f64::max) / (s.p2 - s.p1)
}

#[test]
fn a_shock_along_the_grid_stays_flat() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let duct = |axis: usize, across: [usize; 2]| {
        let mut cells = [across[0]; 3];
        cells[(axis + 1) % 3] = across[1];
        cells[axis] = LENGTH;
        cells
    };
    for (scheme, axis, down, across) in [
        (Scheme::Hllc, 0, false, [1, 12]),
        (Scheme::Ausm, 0, true, [1, 12]),
        (Scheme::Primitive, 1, false, [12, 1]),
        (Scheme::Hllc, 2, false, [6, 4]),
    ] {
        let [rough, flat] = [false, true].map(|damped| roughness(scheme, damped, axis, down, duct(axis, across)));
        println!("{scheme:?}, axis {axis}, down {down}: {rough:.1e} without, {flat:.1e} with");
        assert!(rough > 0.02, "{scheme:?}, axis {axis}: {rough:e}, this shock does not test anything");
        assert!(flat < 0.01, "{scheme:?}, axis {axis}: {flat:e}");
    }
}

/// The largest share of the diffusive flux on the faces at least `margin` from the sides in x and y.
fn largest_weight(app: &App, margin: f64) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let shock = app.get_resource_ref::<ShockAlignedDissipation>().unwrap();
    let mut most: f64 = 0.0;
    let [ni, nj, _] = mesh.dims().map(|n| n as f64);
    mesh.for_each_face(&mut |f| {
        let [x, y, _] = f.centroid;
        if x.min(ni - x).min(y).min(nj - y) >= margin {
            most = most.max(shock.weight(f.owner, f.other, f.area_normal));
        }
    });
    most
}

/// Not one bit changes in a boundary layer, a fan, a slip line and a weak shock. A strong shock at 45° to the
/// grid gets no dissipation.
#[test]
fn other_flows_are_left_alone() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    let gas = move |p: f64, t: f64, u: f64, v: f64| air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), u, v, 0.0, p, t));
    let open = || BoundaryRegistry::default().with_axis(0, SupersonicOutflow).with_axis(1, SupersonicOutflow).with_axis(2, SlipWall);
    type Init = Box<dyn Fn(Vec3) -> ConsVar + Send + Sync>;
    let flows: [(&str, Init); 5] = [
        ("boundary layer at Mach 6", Box::new(move |x| {
            let s = (x[1] / 12.0).min(1.0);
            gas(1e3, 300.0 + 1500.0 * s * (1.0 - s), 2000.0 * s, 0.0)
        })),
        ("expansion", Box::new(move |x| if x[0] < 32.0 { gas(1e5, 300.0, 0.0, 0.0) } else { gas(2e4, 190.0, 420.0, 0.0) })),
        ("slip line", Box::new(move |x| if x[1] < 32.0 { gas(1e4, 300.0, 1500.0, 0.0) } else { gas(1e4, 3000.0, -800.0, 0.0) })),
        ("weak shock", Box::new(move |x| if x[0] < 32.0 { gas(1.4e5, 331.0, 85.0, 0.0) } else { gas(1e5, 300.0, 0.0, 0.0) })),
        ("shock at 45 degrees", Box::new(move |x| {
            let s = MovingShock::into_still_gas(6.0, 1.4, 1.4, 1.0);
            let u = s.u2 * 0.5f64.sqrt();
            let (p, rho, u) = if x[0] + x[1] < 50.0 { (s.p2, s.rho2, u) } else { (s.p1, s.rho1, 0.0) };
            gas(p, p / (rho * air.r_gas), u, u)
        })),
    ];
    for (name, init) in flows {
        let init = std::sync::Arc::new(init);
        for scheme in [Scheme::Hllc, Scheme::Muscl] {
            let [mut plain, mut damped] = [false, true].map(|damped| {
                let init = init.clone();
                app([64, 64, 1], open(), scheme, damped, move |x| init(x))
            });
            // The open sides bend the shock.
            let margin = if name.contains("45") { 24.0 } else { 0.0 };
            let mut most: f64 = 0.0;
            for _ in 0..30 {
                run(&mut plain, 1);
                run(&mut damped, 1);
                most = most.max(largest_weight(&damped, margin));
            }
            println!("{name}, {scheme:?}: {most:.2}");
            if margin > 0.0 {
                assert!(most < 1e-9, "{name}, {scheme:?}: {most}");
            } else {
                assert!(field(&plain) == field(&damped), "{name}, {scheme:?}: {most}");
            }
        }
    }
}

/// A blast in a closed box: the damped flux is the same seen from both sides, so mass and energy stay. The
/// fast path gives the same flow as the plain one.
#[test]
fn a_blast_in_a_box_conserves_mass_and_energy() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    let init = move |x: Vec3| {
        let hot = (x[0] - 9.0).hypot(x[1] - 8.0).hypot(x[2] - 5.0) < 4.0;
        let (p, t) = if hot { (5e6, 3000.0) } else { (1e4, 300.0) };
        air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), 0.0, 0.0, 0.0, p, t))
    };
    let closed = || (0..3).fold(BoundaryRegistry::default(), |b, axis| b.with_axis(axis, SlipWall));
    let mut ends = Vec::new();
    for scheme in [Scheme::Hllc, Scheme::Fast, Scheme::Ausm, Scheme::Muscl, Scheme::Primitive] {
        let mut app = app([24, 20, 12], closed(), scheme, true, init);
        let total = |app: &App| field(app).iter().fold([0.0; 2], |s, u| [s[0] + u.rho, s[1] + u.rho_e]);
        let before = total(&app);
        let mut most: f64 = 0.0;
        for _ in 0..40 {
            run(&mut app, 1);
            most = most.max(largest_weight(&app, 0.0));
        }
        assert_eq!(most, 1.0, "{scheme:?}: nothing was damped");
        for (a, b) in total(&app).into_iter().zip(before) {
            assert!((a / b - 1.0).abs() < 1e-12, "{scheme:?}: {a} {b}");
        }
        ends.push(field(&app));
    }
    let difference = ends[0].iter().zip(&ends[1]).map(|(a, b)| (a.rho / b.rho - 1.0).abs()).fold(0.0, f64::max);
    assert!(difference < 1e-12, "fast path: {difference:e}");
}
