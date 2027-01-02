//! The state behind an inflow with a prescribed mass flow and temperature.

use field_core::BoundarySide::{self, *};
use field_efvm_boundary::{BoundaryCondition, MassFlowInflow, SubsonicInflow};
use field_efvm_eos::{EquilibriumAir, Eos, IdealGas, ThermallyPerfectGas};
use field_efvm_state::{InflowMisfit, PrimVar};

const SIDES: [BoundarySide; 6] = [XLo, XHi, YLo, YHi, ZLo, ZHi];

/// Direction with the part `normal` of its length along the inward normal of `side`, and that sign.
fn inward(side: BoundarySide, normal: f64) -> ([f64; 3], f64) {
    let sign = if (side as usize).is_multiple_of(2) { 1.0 } else { -1.0 };
    let mut direction = [0.0; 3];
    direction[side.axis()] = sign * normal;
    direction[(side.axis() + 1) % 3] = (1.0 - normal * normal).sqrt();
    (direction, sign)
}

fn gases() -> [(Box<dyn Eos>, &'static str, f64); 3] {
    [
        (Box::new(IdealGas::air()), "perfect gas", 1e-12),
        (Box::new(ThermallyPerfectGas::air()), "gas with variable heat", 1e-9),
        (Box::new(EquilibriumAir), "equilibrium air", 1e-6),
    ]
}

/// On every side, for every gas law and pressure: the stated temperature and mass flow per area of the
/// side, and the pressure of the gas inside, whatever its temperature and speed.
#[test]
fn flow_and_temperature_hold_at_any_pressure() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for (eos, name, tolerance) in gases() {
        for side in SIDES {
            for (p, t_inside) in [(2e3, 300.0), (1e5, 2500.0), (1e6, 900.0)] {
                for (t, normal) in [(400.0, 1.0), (1500.0, 0.6), (4000.0, 0.9)] {
                    let rho = eos.isothermal_wall_ghost_density(p / (eos.r_gas() * t_inside), p, t_inside, t_inside);
                    let interior = eos.prim_to_cons(&PrimVar::new(rho, -40.0, 70.0, 15.0, p, t_inside));
                    let (direction, sign) = inward(side, normal);
                    // Mach number about 0.1.
                    let flow = 0.1 * p * (eos.gamma(t) / (eos.r_gas() * t)).sqrt();
                    let bc = MassFlowInflow::new(flow, t, direction.map(|d| 3.0 * d));
                    let q = eos.cons_to_prim(&bc.ghost(&interior, side, &*eos));
                    let case = format!("{name}, {side:?}, {p} Pa, {t} K: {q:?}");
                    let velocity = [q.u, q.v, q.w];
                    assert!((q.t / t - 1.0).abs() < tolerance, "{case}");
                    assert!((q.p / eos.pressure(&interior) - 1.0).abs() < tolerance, "{case}");
                    assert!((q.rho * sign * velocity[side.axis()] / flow - 1.0).abs() < 1e-12, "{case}");
                    let speed = velocity.iter().map(|v| v * v).sum::<f64>().sqrt();
                    for k in 0..3 {
                        assert!((velocity[k] - speed * direction[k]).abs() < 1e-12 * speed, "{case}");
                    }
                }
            }
        }
    }
}

/// Too low a pressure inside: normal Mach number 1 at a higher pressure, same mass flow and temperature.
/// The change is continuous.
#[test]
fn a_choked_inflow_has_sonic_flow() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for (eos, name, tolerance) in gases() {
        let (t, flow) = (800.0, 300.0);
        let bc = MassFlowInflow::new(flow, t, [1.0, 0.5, 0.0]);
        let state = |p: f64| {
            let rho = eos.isothermal_wall_ghost_density(p / (eos.r_gas() * 300.0), p, 300.0, 300.0);
            let ghost = bc.ghost(&eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, 300.0)), XLo, &*eos);
            let q = eos.cons_to_prim(&ghost);
            (q, q.u / eos.sound_speed(&ghost))
        };
        let (choked, mach) = state(1e3);
        assert!((mach - 1.0).abs() < 1e-6, "{name}: Mach {mach}");
        assert!((choked.t / t - 1.0).abs() < tolerance.max(1e-9), "{name}: {choked:?}");
        assert!((choked.rho * choked.u / flow - 1.0).abs() < 1e-12, "{name}: {choked:?}");
        let (above, mach) = state(1.001 * choked.p);
        assert!(mach < 1.0 && (above.p / choked.p - 1.001).abs() < 1e-6, "{name}: {above:?}");
        let (below, _) = state(0.999 * choked.p);
        assert!((below.p / choked.p - 1.0).abs() < 1e-6, "{name}: {below:?}");
    }
}

/// On every side and for every gas law: gas that runs out faster than the inflow comes in is a misfit, and
/// so is too low a pressure; gas at rest, or running in, is none.
#[test]
fn backflow_and_choking_are_misfits() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for (eos, name, _) in gases() {
        for side in SIDES {
            let (direction, sign) = inward(side, 0.8);
            // 34 m/s at 1e5 Pa and 300 K.
            let bc = MassFlowInflow::new(40.0, 300.0, direction);
            let misfit = |p: f64, speed: f64| {
                let rho = eos.isothermal_wall_ghost_density(p / (eos.r_gas() * 300.0), p, 300.0, 300.0);
                let mut velocity = [50.0; 3];
                velocity[side.axis()] = sign * speed;
                let [u, v, w] = velocity;
                bc.inflow_misfit(&eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, 300.0)), side, &*eos)
            };
            let found = [(1e5, 100.0), (1e5, 0.0), (1e5, -30.0), (1e5, -40.0), (5e3, 0.0)]
                .map(|(p, speed)| misfit(p, speed));
            let expected = [None, None, None, Some(InflowMisfit::Stopped), Some(InflowMisfit::Choked)];
            assert_eq!(found, expected, "{name}, {side:?}");
        }
    }
}

/// What the documentation of `SubsonicInflow` says: mass flow holds, temperature goes with the pressure.
#[test]
fn a_fixed_density_lets_the_temperature_follow_the_pressure() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    let bc = SubsonicInflow { rho: 1e5 / (air.r_gas * 300.0), u: 20.0, v: 0.0, w: 0.0, t: 300.0 };
    let interior = air.prim_to_cons(&PrimVar::new(2.0, 5.0, 0.0, 0.0, 2.5e5, 2.5e5 / (2.0 * air.r_gas)));
    let q = air.cons_to_prim(&bc.ghost(&interior, XLo, &air));
    assert!((q.t / 750.0 - 1.0).abs() < 1e-12 && (q.rho * q.u / (bc.rho * 20.0) - 1.0).abs() < 1e-12, "{q:?}");
}

#[test]
#[should_panic(expected = "must point into the domain")]
fn a_direction_out_of_the_domain_is_refused() {
    let air = IdealGas::air();
    let interior = air.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 1e5, 1e5 / (1.2 * air.r_gas)));
    MassFlowInflow::new(1.0, 300.0, [1.0, 0.0, 0.0]).ghost(&interior, XHi, &air);
}

#[test]
fn senseless_values_are_refused() {
    for (flow, t, direction) in [
        (0.0, 300.0, [1.0, 0.0, 0.0]),
        (-1.0, 300.0, [1.0, 0.0, 0.0]),
        (f64::NAN, 300.0, [1.0, 0.0, 0.0]),
        (1.0, 0.0, [1.0, 0.0, 0.0]),
        (1.0, f64::INFINITY, [1.0, 0.0, 0.0]),
        (1.0, 300.0, [0.0; 3]),
        (1.0, 300.0, [f64::NAN, 1.0, 0.0]),
    ] {
        let made = std::panic::catch_unwind(|| MassFlowInflow::new(flow, t, direction));
        assert!(made.is_err(), "{flow}, {t}, {direction:?}");
    }
}
