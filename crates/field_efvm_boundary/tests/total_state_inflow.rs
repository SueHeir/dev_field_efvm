//! The state behind an inflow with a prescribed total state, and what it does where no inflow fits.

use field_core::BoundarySide::{self, *};
use field_efvm_boundary::{BoundaryCondition, TotalStateInflow};
use field_efvm_eos::{Eos, IdealGas, ThermallyPerfectGas};
use field_efvm_riemann::{Hllc, RiemannFlux};
use field_efvm_state::{ConsVar, InflowMisfit, PrimVar};

const SIDES: [BoundarySide; 6] = [XLo, XHi, YLo, YHi, ZLo, ZHi];

fn gas(p: f64, t: f64, velocity: [f64; 3]) -> ConsVar {
    let air = IdealGas::air();
    let [u, v, w] = velocity;
    air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), u, v, w, p, t))
}

fn near(got: f64, expected: f64, scale: f64, what: &str) {
    assert!((got - expected).abs() < 1e-12 * scale, "{what}: {got}, not {expected}");
}

/// Sign of the outward normal.
fn outward(side: BoundarySide) -> f64 {
    if (side as usize).is_multiple_of(2) { -1.0 } else { 1.0 }
}

fn outgoing_invariant(state: &ConsVar, side: BoundarySide) -> f64 {
    let air = IdealGas::air();
    outward(side) * state.velocity()[side.axis()] + 2.0 * air.sound_speed(state) / (air.gamma - 1.0)
}

/// Total pressure and total temperature.
fn totals(state: &ConsVar) -> [f64; 2] {
    let air = IdealGas::air();
    let q = air.cons_to_prim(state);
    let t0 = q.t + (q.u * q.u + q.v * q.v + q.w * q.w) / (2.0 * air.cp_const());
    [q.p * (t0 / q.t).powf(air.gamma / (air.gamma - 1.0)), t0]
}

/// Direction with the part `normal` of its length along the inward normal of `side`.
fn inward(side: BoundarySide, normal: f64) -> [f64; 3] {
    let mut direction = [0.0; 3];
    direction[side.axis()] = -outward(side) * normal;
    direction[(side.axis() + 1) % 3] = (1.0 - normal * normal).sqrt();
    direction
}

/// An inflow that fits has the total state, the direction and the outgoing invariant; any other stands
/// still with the total state, or has normal Mach number 1, and says so.
#[test]
fn total_state_and_outgoing_invariant() {
    let air = IdealGas::air();
    let (p0, t0) = (1.2e5, 320.0);
    let a0 = (air.gamma * air.r_gas * t0).sqrt();
    let mut found = [0; 3];
    for side in SIDES {
        for normal in [1.0, 0.8, 0.1] {
            let direction = inward(side, normal);
            let inflow = TotalStateInflow::new(p0, t0, direction.map(|d| 7.0 * d));
            for n in -20..=60 {
                for t in [150.0, 290.0, 300.0, 400.0] {
                    let mach = 0.05 * f64::from(n);
                    let a = (air.gamma * air.r_gas * t).sqrt();
                    let interior = gas(9.0e4, t, direction.map(|d| mach * a * d));
                    let ghost = inflow.ghost(&interior, side, &air);
                    let [p, temperature] = totals(&ghost);
                    near(p, p0, p0, "total pressure");
                    near(temperature, t0, t0, "total temperature");
                    let velocity = ghost.velocity();
                    let speed: f64 = (0..3).map(|d| velocity[d] * direction[d]).sum();
                    for d in 0..3 {
                        near(velocity[d], speed * direction[d], a0, "direction");
                    }
                    let sound = air.sound_speed(&ghost);
                    let asked = outgoing_invariant(&interior, side);
                    let kept = outgoing_invariant(&ghost, side);
                    let name = format!("{side:?}, normal part {normal}, Mach {mach}, {t} K");
                    match inflow.misfit(&interior, side, &air) {
                        None => {
                            near(kept, asked, a0, &name);
                            assert!(speed > 0.0 && normal * speed < sound, "{name}: {speed}");
                            found[0] += 1;
                        }
                        Some(InflowMisfit::Stopped) => {
                            assert_eq!(velocity, [0.0; 3], "{name}");
                            assert!(asked >= kept, "{name}: an inflow fits");
                            near(air.pressure(&ghost), p0, p0, &name);
                            found[1] += 1;
                        }
                        Some(InflowMisfit::Choked) => {
                            near(normal * speed, sound, a0, &name);
                            assert!(asked <= kept, "{name}: a slower inflow fits");
                            found[2] += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(found.iter().all(|&n| n > 100), "{found:?}");
}

/// The gas of the inflow itself is given back, from Mach 0.05 up to 0.95.
#[test]
fn its_own_gas_fits() {
    let air = IdealGas::air();
    for side in SIDES {
        for n in 1..=19 {
            let a = (air.gamma * air.r_gas * 300.0).sqrt();
            let interior = gas(1e5, 300.0, inward(side, 0.9).map(|d| 0.05 * f64::from(n) * a * d));
            let [p0, t0] = totals(&interior);
            let inflow = TotalStateInflow::new(p0, t0, inward(side, 0.9));
            assert_eq!(inflow.misfit(&interior, side, &air), None);
            let ghost = inflow.ghost(&interior, side, &air);
            near(ghost.rho, interior.rho, interior.rho, "density");
            near(ghost.rho_e, interior.rho_e, interior.rho_e, "energy");
            for d in 0..3 {
                near(ghost.velocity()[d], interior.velocity()[d], a, "velocity");
            }
        }
    }
}

/// A sound wave that arrives at Mach number `M` comes back with `-(1 - M) / (1 + M)` of its pressure.
#[test]
fn reflection_of_sound() {
    let air = IdealGas::air();
    let (p, t) = (1e5, 300.0);
    let a = (air.gamma * air.r_gas * t).sqrt();
    let rho = p / (air.r_gas * t);
    for mach in [0.05, 0.3, 0.8] {
        let u = mach * a;
        let [p0, t0] = totals(&gas(p, t, [u, 0.0, 0.0]));
        let inflow = TotalStateInflow::new(p0, t0, [1.0, 0.0, 0.0]);
        let dp = 1e-5 * p;
        let density = rho + dp / (a * a);
        let pulse = gas(p + dp, (p + dp) / (density * air.r_gas), [u - dp / (rho * a), 0.0, 0.0]);
        let q = air.cons_to_prim(&inflow.ghost(&pulse, XLo, &air));
        let reflected = 0.5 * (q.p - p + rho * a * (q.u - u)) / dp;
        let expected = -(1.0 - mach) / (1.0 + mach);
        println!("Mach {mach}: a pulse comes back with {reflected:.5} of its pressure");
        assert!((reflected - expected).abs() < 1e-4, "{reflected}, not {expected}");
    }
}

/// Where no inflow fits, the face sees the gas of the reservoir at rest: nothing crosses it if the gas
/// inside is the same, and gas that runs back leaves.
#[test]
fn fluxes_where_no_inflow_fits() {
    let air = IdealGas::air();
    let inflow = TotalStateInflow::new(1e5, 300.0, [1.0, 0.0, 0.0]);
    let flux = |interior: &ConsVar| {
        assert_eq!(inflow.misfit(interior, XLo, &air), Some(InflowMisfit::Stopped));
        Hllc.flux(&inflow.ghost(interior, XLo, &air), interior, &air, 0)
    };
    let rest = flux(&gas(1e5, 300.0, [0.0; 3]));
    near(rest.rho, 0.0, 1e-3, "mass flux");
    near(rest.rho_e, 0.0, 1e2, "energy flux");
    near(rest.rho_u, 1e5, 1e5, "pressure on the face");
    // Backflow: mass and energy leave, slower than in the cell, with the enthalpy of the gas inside.
    let back = gas(1e5, 300.0, [-17.0, 0.0, 0.0]);
    let out = flux(&back);
    assert!(out.rho < 0.0 && out.rho > back.rho_u, "{out:?}");
    let enthalpy = (back.rho_e + 1e5) / back.rho;
    assert!((out.rho_e / out.rho / enthalpy - 1.0).abs() < 0.02, "{out:?}");
    // Hotter gas that moves in: the reservoir follows, slower than the gas inside.
    let speed = 0.05 * (air.gamma * air.r_gas * 310.0).sqrt();
    let hot = gas(1e5, 310.0, [speed, 0.0, 0.0]);
    let slow = flux(&hot);
    println!("hot gas moves in with {:.2}, the face lets in {:.2} kg/(m²·s)", hot.rho_u, slow.rho);
    assert!(slow.rho > 0.0 && slow.rho < hot.rho_u, "{slow:?}");
}

#[test]
#[should_panic(expected = "calorically perfect")]
fn other_gases_are_refused() {
    let air = ThermallyPerfectGas::air();
    let interior = air.prim_to_cons(&PrimVar::new(1.0, 50.0, 0.0, 0.0, air.r_gas() * 300.0, 300.0));
    TotalStateInflow::new(1e5, 300.0, [1.0, 0.0, 0.0]).ghost(&interior, XLo, &air);
}

#[test]
#[should_panic(expected = "must point into the domain")]
fn a_direction_out_of_the_domain_is_refused() {
    let interior = gas(1e5, 300.0, [0.0; 3]);
    TotalStateInflow::new(1e5, 300.0, [1.0, 0.0, 0.0]).ghost(&interior, XHi, &IdealGas::air());
}

#[test]
fn impossible_input_is_refused() {
    let x = [1.0, 0.0, 0.0];
    for (p0, t0, direction) in [
        (0.0, 300.0, x),
        (f64::NAN, 300.0, x),
        (1e5, -1.0, x),
        (1e5, f64::INFINITY, x),
        (1e5, 300.0, [0.0; 3]),
        (1e5, 300.0, [f64::NAN, 1.0, 0.0]),
    ] {
        let made = std::panic::catch_unwind(|| TotalStateInflow::new(p0, t0, direction));
        assert!(made.is_err(), "{p0}, {t0}, {direction:?}");
    }
}
