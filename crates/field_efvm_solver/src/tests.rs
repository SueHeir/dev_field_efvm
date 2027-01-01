//! End-to-end solver tests: assemble a real `App` on a `UniformMesh` and drive it
//! through forward-Euler steps. These exercise the full FIELD↔dev_field_efvm seam —
//! state registration, field resize, halo, boundary fill, the `for_each_face`
//! flux scatter, and the integrator — not just isolated functions.
//!
//! # Every test here holds the MPI gate, and why
//!
//! Each test below builds its **own** `App`, so with the `mpi_backend` feature on
//! each one gets its own `MpiCommBackend` over `MPI_COMM_WORLD` from FIELD's
//! `CommPlugin`, and `cfl_system` / `cfl_generic_system` then call
//! `MPI_Allreduce` on it once per step.
//!
//! **The guarantee the production path relies on is one MPI-calling thread per
//! process.** A dev_field_efvm run is a single `App` built and driven by the
//! thread that created it; no system in this repo hands `CommResource` to a
//! worker thread. That is all `MPI_THREAD_SINGLE` allows, and
//! `MPI_THREAD_SINGLE` is all the stack has — `grass_mpi` bootstraps with
//! `mpi::initialize()`, i.e. plain `MPI_Init`, and never asks for more. It is
//! also the promise behind `unsafe impl Send + Sync for MpiCommBackend`.
//! Production neither needs nor may assume concurrent MPI.
//!
//! libtest is what breaks that promise: it runs these tests one per core, so
//! several threads sit inside `PMPI_Allreduce` at once and OpenMPI corrupts its
//! own heap (`free(): invalid size`, or a bogus `MPI_ERR_OP` from a trampled
//! datatype/op handle) on a minority of runs. The abort is in the harness's
//! request, not in the solver, so the harness is where it is fixed:
//! [`cfd_test_harness::serialize_mpi`] is taken as the first statement of every
//! test here, which keeps at most one thread inside MPI and orders each MPI call
//! after the previous one. Measured rates are in
//! `examples/VERIFICATION.md`; `ci/mpi-thread-flake-repro.sh` is the reproducer.
//!
//! The guard must be the first local in the test: locals drop in reverse order,
//! so a guard bound first is released last — after the `App` and its
//! communicator, whose drop is itself an MPI call.

use super::*;
use field_efvm_eos::{sutherland_viscosity, Eos, IdealGas};
use field_efvm_state::{CfdState, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
};

fn mesh_cfg() -> UniformMeshConfig {
    UniformMeshConfig {
        nx: 16,
        ny: 4,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.25, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// A uniform flow must stay *exactly* uniform: every face sees identical L/R
/// states, so the Rusanov dissipation vanishes and opposing-face physical fluxes
/// cancel to give zero RHS. Any sign or area/volume error in the scatter breaks
/// this immediately.
#[test]
fn uniform_flow_is_preserved() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let eos = IdealGas::air();
    let u_uniform = eos.prim_to_cons(&PrimVar::new(1.0, 30.0, 0.0, 0.0, 100_000.0, 348.4));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
        .add_plugins(CfdStatePlugin::new(move |_x| u_uniform))
        .add_plugins(IdealGasPlugin)
        .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig::default()));
    app.prepare();
    for _ in 0..25 {
        app.run();
    }

    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    for (c, u) in state.u.iter().enumerate() {
        assert!(
            (u.rho - u_uniform.rho).abs() < 1e-9
                && (u.rho_u - u_uniform.rho_u).abs() < 1e-6
                && (u.rho_e - u_uniform.rho_e).abs() < 1e-3,
            "cell {c} drifted: {u:?} vs {u_uniform:?}",
        );
    }
    // The clock actually advanced (CFL produced a finite dt and steps ran).
    let ss = app.get_resource_ref::<SolverState>().unwrap();
    assert_eq!(ss.step, 25);
    assert!(ss.dt.is_finite() && ss.dt > 0.0);
}

/// A quiescent Sod-like discontinuity: the flux scatter is conservative, so while
/// the waves stay away from the (quiescent) domain ends total interior mass is
/// conserved — and the field genuinely evolves (the contact/shock move).
#[test]
fn sod_conserves_mass_and_evolves() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let eos = IdealGas::air();
    let left = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 100_000.0, 348.4));
    let right = eos.prim_to_cons(&PrimVar::new(0.125, 0.0, 0.0, 0.0, 10_000.0, 278.7));
    let init = move |x: field_core::Vec3| if x[0] < 0.5 { left } else { right };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();

    let mass = |app: &App| -> f64 {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        (0..mesh.n_cells_total())
            .filter(|&c| mesh.is_local_cell(c))
            .map(|c| state.u[c].rho * mesh.cell_volume(c))
            .sum()
    };

    let m0 = mass(&app);
    // The middle cell value before stepping (used to confirm evolution).
    let mid_before = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        state.u[mesh.idx(8, 2, 2)]
    };

    for _ in 0..15 {
        app.run();
    }

    let m1 = mass(&app);
    // Conservation is exact in exact arithmetic (the two-sided face scatter
    // telescopes); the residual is pure FP round-off in the flux accumulation.
    // 1e-6 is far below any real (O(1)) conservation bug, far above FP noise.
    assert!(
        (m1 - m0).abs() / m0 < 1e-6,
        "interior mass not conserved: {m0} -> {m1}",
    );

    let (mid_after, all_finite) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let finite = state.u.iter().all(|u| {
            u.rho.is_finite() && u.rho_u.is_finite() && u.rho_e.is_finite() && u.rho > 0.0
        });
        (state.u[mesh.idx(8, 2, 2)], finite)
    };
    assert!(all_finite, "non-finite or negative density appeared");
    assert!(
        (mid_after.rho_u - mid_before.rho_u).abs() > 1.0,
        "expected the discontinuity to drive momentum at the interface",
    );
}

/// A closed box (slip walls on all six sides) with a central pressure pulse:
/// walls reflect normal momentum so *no* mass crosses any boundary, hence total
/// mass is conserved to FP precision while the pulse expands and reflects. This
/// exercises the real `BoundaryPlugin` ghost-fill, not just the BC math.
#[test]
fn closed_box_conserves_mass_under_slip_walls() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_boundary::{BoundaryRegistry, SlipWall};

    let eos = IdealGas::air();
    let center = [0.5, 0.125, 0.125];
    let init = move |x: field_core::Vec3| {
        let r2 = (0..3).map(|d| (x[d] - center[d]).powi(2)).sum::<f64>();
        let p = if r2 < 0.15 * 0.15 { 3e5 } else { 1e5 };
        eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, p, p / (1.0 * 287.058)))
    };
    let walls = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();

    let mass = |app: &App| -> f64 {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        (0..mesh.n_cells_total())
            .filter(|&c| mesh.is_local_cell(c))
            .map(|c| state.u[c].rho * mesh.cell_volume(c))
            .sum()
    };
    let m0 = mass(&app);
    for _ in 0..30 {
        app.run();
    }
    let m1 = mass(&app);
    assert!(
        (m1 - m0).abs() / m0 < 1e-9,
        "slip-wall box leaked mass: {m0} -> {m1}",
    );
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    assert!(
        state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
        "non-finite or negative density in closed box",
    );
}

/// The structured fast path (`FastFluxPlugin` / `flux_fast_system`) must produce
/// the same solution as the generic `for_each_face` path (`FluxPlugin`) — same
/// flux, same scatter, just monomorphized + cached. Run a Sod discontinuity both
/// ways and compare cell-for-cell.
#[test]
fn fast_path_matches_generic() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_riemann::Rusanov;

    let eos = IdealGas::air();
    let left = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 100_000.0, 348.4));
    let right = eos.prim_to_cons(&PrimVar::new(0.125, 0.0, 0.0, 0.0, 10_000.0, 278.7));
    let init = move |x: field_core::Vec3| if x[0] < 0.5 { left } else { right };

    let run = |fast: bool| -> Vec<field_efvm_state::ConsVar> {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() });
        app.add_plugins(CfdStatePlugin::new(init));
        app.add_plugins(IdealGasPlugin);
        app.add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default());
        app.add_plugins(IntegratorPlugin::euler());
        app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
        if fast {
            app.add_plugins(FastFluxPlugin::new(Rusanov));
        } else {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        app.prepare();
        for _ in 0..12 {
            app.run();
        }
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        state.u.clone()
    };

    let generic = run(false);
    let fast = run(true);
    for (g, f) in generic.iter().zip(fast.iter()) {
        assert!(
            (g.rho - f.rho).abs() < 1e-10
                && (g.rho_u - f.rho_u).abs() < 1e-7
                && (g.rho_e - f.rho_e).abs() < 1e-3,
            "fast path diverged from generic: {g:?} vs {f:?}",
        );
    }
}

/// Validate the viscous operator directly. With `u_x = a·y²` on a uniform
/// (ρ, p) field, the inviscid x-momentum RHS vanishes (no x-variation; `v=0`)
/// and the central second difference of a quadratic is exact, so one forward-Euler
/// step must change `ρu` by exactly `dt · μ · d²u/dy² = dt · μ · 2a` at an interior
/// cell. Viscous-off must give ~zero change.
#[test]
fn viscous_operator_matches_laplacian() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let a = 10.0;
    let eos = IdealGas::air();
    let t0 = 100_000.0 / (1.0 * 287.058);
    let init = move |x: field_core::Vec3| {
        eos.prim_to_cons(&PrimVar::new(1.0, a * x[1] * x[1], 0.0, 0.0, 100_000.0, t0))
    };
    let cfg = UniformMeshConfig {
        nx: 6,
        ny: 8,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 1.0, 0.5],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let step = |viscous: bool| -> (f64, f64) {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg.clone() })
            .add_plugins(CfdStatePlugin::new(init))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
            .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
            .add_plugins(IntegratorPlugin::euler())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.3,
                fixed_dt: None,
                viscous,
            }));
        app.prepare();
        let cell = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            mesh.idx(3, 4, 2) // interior in every axis → fully-interior stencil
        };
        let before = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            state.u[cell].rho_u
        };
        app.run();
        let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
        let after = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            state.u[cell].rho_u
        };
        ((after - before) / dt, dt)
    };

    let (rhs_visc, _) = step(true);
    let (rhs_inv, _) = step(false);

    // The inviscid RHS is identical in both runs (same field; Rusanov's *numerical*
    // dissipation on tangential momentum across the y-faces is large but cancels
    // in the difference). What remains is exactly the physical viscous operator
    // the `viscous_system` added: μ · d²(a·y²)/dy² = μ · 2a, with the central
    // second difference of a quadratic being exact.
    let viscous_contribution = rhs_visc - rhs_inv;
    let expected = sutherland_viscosity(t0) * 2.0 * a;
    assert!(
        (viscous_contribution - expected).abs() / expected.abs() < 1e-4,
        "viscous operator gave {viscous_contribution}, expected μ·2a = {expected}",
    );
}

// ─── The MUSCL / SolverConfig contract ───────────────────────────────────────
//
// `SolverConfig` once carried a `muscl: bool`, documented as selecting 2nd-order
// MUSCL reconstruction. It was initialised at 45 call sites across 29 files and
// read by none, so a config-driven run asking for MUSCL got 1st order and no
// warning. (Counted against main @ 4e1fd11; the count grew with every rebase,
// which is itself the argument — the field was spreading, not converging.) The
// flag is
// gone rather than wired, because the real selector — which flux plugin is added
// — already carries strictly more information (the Riemann solver and the slope
// limiter), and because only one plugin may own `MeshScheduleSet::Flux`: two
// systems there would both accumulate into the same RHS. The two tests below pin
// both halves of that decision.

/// The plugin, and only the plugin, selects reconstruction order. Two apps that
/// differ in *nothing* but `FluxPlugin` vs `MusclPlugin` — same mesh, IC, EOS,
/// integrator, boundaries and `SolverConfig` — must evolve differently, and only
/// the MUSCL one may carry the slope buffer.
///
/// A closed box with a pressure pulse makes the difference a dissipation
/// measurement: minmod-limited slopes smear the peak less than the piecewise-
/// constant sweep, which is the same direction `test_cfd`'s forest-mesh MUSCL
/// test asserts. If reconstruction were ever (re-)wired to a config field, the
/// two runs here would coincide and this test would fail.
#[test]
fn muscl_is_a_plugin_choice_not_a_config_field() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let eos = IdealGas::air();
    let pulse = move |x: field_core::Vec3| {
        let r2 = (x[0] - 0.5).powi(2) + (x[1] - 0.125).powi(2);
        let p = if r2 < 0.1 * 0.1 { 2.0e5 } else { 1.0e5 };
        eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, p, p / 287.058))
    };
    // Identical for both runs: the config says nothing about spatial order.
    let config = SolverConfig { cfl: 0.3, fixed_dt: None, viscous: false };
    let closed_box = || {
        field_efvm_boundary::BoundaryRegistry::default()
            .with_axis(0, field_efvm_boundary::SlipWall)
            .with_axis(1, field_efvm_boundary::SlipWall)
            .with_axis(2, field_efvm_boundary::SlipWall)
    };

    // (peak pressure after `steps`, whether the slope buffer was registered)
    let run = |muscl: bool| -> (f64, bool) {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
            .add_plugins(CfdStatePlugin::new(pulse))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::new(closed_box()))
            .add_plugins(IntegratorPlugin::euler());
        if muscl {
            app.add_plugins(MusclPlugin::<UniformMesh>::rusanov());
        } else {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        app.add_plugins(SolverPlugin::<UniformMesh>::new(config));
        app.prepare();
        for _ in 0..20 {
            app.run();
        }
        let has_slopes = app.get_resource_ref::<ReconScratch>().is_some();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let peak = (0..mesh.n_cells_total())
            .filter(|&c| mesh.is_local_cell(c))
            .map(|c| IdealGas::air().pressure(&state.u[c]))
            .fold(0.0f64, f64::max);
        (peak, has_slopes)
    };

    let (peak_muscl, slopes_muscl) = run(true);
    let (peak_first, slopes_first) = run(false);

    assert!(slopes_muscl, "MusclPlugin must register the slope buffer");
    assert!(
        !slopes_first,
        "FluxPlugin must not register a slope buffer — if it does, the two paths are \
         no longer distinguishable by plugin choice",
    );
    assert!(
        peak_muscl.is_finite() && peak_first.is_finite(),
        "both runs must stay physical: muscl {peak_muscl}, 1st order {peak_first}",
    );
    // The pulse decayed in both runs, and MUSCL kept measurably more of it. The
    // margin is 0.1%, far above FP noise and far below the ~4% difference these
    // 20 steps actually produce, so this is a selection test and not an accuracy
    // band in disguise.
    assert!(
        peak_muscl > peak_first * 1.001,
        "swapping FluxPlugin for MusclPlugin changed nothing — reconstruction order \
         is not being selected by the plugin: peak {peak_muscl:.1} (MUSCL) vs \
         {peak_first:.1} (1st order)",
    );
}

/// The config side of the same contract: `[solver]` is `deny_unknown_fields`, so
/// a TOML asking for a knob `SolverConfig` does not have fails loudly instead of
/// being dropped. Without this, deleting `muscl` would only have traded a field
/// nobody read for a key nobody read — the same silent 1st-order run.
#[test]
fn solver_config_rejects_an_unknown_key() {
    // Takes the gate even though this test is pure `toml::from_str` and touches
    // no MPI: `ci/assert-mpi-gate.py` is a per-*binary* check, and this binary
    // has tests that do. One ungated test here is enough to let libtest run a
    // gated one concurrently with it, which is the whole failure mode.
    let _mpi = cfd_test_harness::serialize_mpi();
    // The fields that exist still parse, and defaults still fill the rest.
    let ok: SolverConfig = toml::from_str("cfl = 0.25\nviscous = true\n").expect("valid [solver]");
    assert_eq!(ok.cfl, 0.25);
    assert!(ok.viscous);
    assert!(ok.fixed_dt.is_none());
    let empty: SolverConfig = toml::from_str("").expect("empty [solver] is all defaults");
    assert_eq!(empty.cfl, SolverConfig::default().cfl);

    // A config asking for MUSCL is an error, and the error names the key.
    let err = toml::from_str::<SolverConfig>("cfl = 0.25\nmuscl = true\n")
        .expect_err("`muscl` is not a SolverConfig field and must not be ignored");
    let message = err.to_string();
    assert!(
        message.contains("muscl"),
        "the error must name the rejected key so the user knows to add MusclPlugin \
         instead; got: {message}",
    );
    // Not special-cased: any unknown key is rejected the same way.
    assert!(toml::from_str::<SolverConfig>("cfl = 0.25\nclf = 0.9\n").is_err());
}

/// Calorically perfect `IdealGas` must remain bit-for-bit identical through
/// the extended `Eos` trait (`cp`, `gamma`, `thermal_conductivity_cp`).
#[test]
fn ideal_gas_bit_for_bit_unchanged() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_eos::{thermal_conductivity_cp, thermal_conductivity_pr, Prandtl};

    let gas = IdealGas::air();
    let pr = Prandtl::AIR;
    for &t in &[200.0, 288.15, 300.0, 1000.0, 3000.0] {
        let mu = sutherland_viscosity(t);
        let k_old = thermal_conductivity_pr(mu, gas.gamma, gas.r_gas, pr);
        let k_new = thermal_conductivity_cp(mu, gas.cp(t), pr);
        assert_eq!(k_old.to_bits(), k_new.to_bits(), "kappa drifted at T={t}");
        assert_eq!(gas.gamma.to_bits(), gas.gamma(t).to_bits(), "gamma drifted at T={t}");
    }
}

/// Positivity tripwire must catch negative internal energy, zero density, and
/// NaN under `ThermallyPerfectGas::air()` without clamping or hiding them.
#[test]
fn thermally_perfect_positivity_tripwire_catches_negative_energy() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_eos::ThermallyPerfectGas;

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 1,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 0.25, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let air = ThermallyPerfectGas::air();
    let ok_u = air.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1e5, 348.0));
    let mut state = CfdState {
        u: vec![ok_u; mesh.n_cells_total()],
        ..Default::default()
    };

    // Inject negative internal energy (rho_e < KE) in interior cell (2, 0, 0).
    let bad_c = mesh.idx(2, 0, 0);
    state.u[bad_c] = ConsVar::new(1.0, 200.0, 0.0, 0.0, 1000.0); // KE = 20000 > rho_e

    let mut scan = PositivityScan::new();
    let violated = scan_positivity(&mesh, &state, &air, 7, 1e-4, &mut scan);
    assert!(violated);
    assert!(scan.tripped());
    let v = scan.violation().unwrap();
    assert_eq!(v.ijk, [2, 0, 0]);
    assert!(v.p < 0.0, "expected negative pressure, got {}", v.p);
}

/// End-to-end smoke test: `ThermallyPerfectGasPlugin::air()` runs cleanly with
/// viscous Navier-Stokes, `IsothermalWall`, and `PositivityTripwirePlugin`.
#[test]
fn thermally_perfect_viscous_isothermal_wall_app_runs() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, IsothermalWall, SlipWall};
    use field_efvm_eos::ThermallyPerfectGas;
    use field_core::BoundarySide;

    let air = ThermallyPerfectGas::air();
    let r = air.r_gas();
    let t_init = 2000.0;
    let p_init = 1e5;
    let rho_init = p_init / (r * t_init);
    let u_init = air.prim_to_cons(&PrimVar::new(rho_init, 0.0, 0.0, 0.0, p_init, t_init));

    let mut bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::YLo, IsothermalWall::stationary(300.0));
    bcs.set(BoundarySide::YHi, IsothermalWall::stationary(2000.0));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 2,
            ny: 8,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.02, 0.02, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| u_init))
    .add_plugins(ThermallyPerfectGasPlugin::air())
    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        viscous: true,
        fixed_dt: None,
    }))
    .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    app.prepare();
    for _ in 0..9 {
        app.run(); // 3 RK3 steps
    }

    let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
    assert!(!tw.0.tripped(), "positivity tripped: {:?}", tw.0.violation());
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    // Cell adjacent to the cold 300 K wall must have cooled below 2000 K.
    let t_near_wall = air.temperature(&state.u[mesh.idx(0, 0, 0)]);
    assert!(
        t_near_wall < t_init && t_near_wall > 300.0,
        "expected cooling near 300 K isothermal wall, got T={t_near_wall}"
    );
}

/// Positivity tripwire catches negative internal energy under
/// `EquilibriumAir::air()` without clamping or hiding it.
#[test]
fn equilibrium_air_positivity_catches_negative_energy() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_eos::EquilibriumAir;
    use field_core::FieldData;

    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx: 4,
        ny: 1,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 0.25, 0.25],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let air = EquilibriumAir::air();
    let rho = air.density_from_p_t_eq(1e5, 4000.0);
    let u_ok = air.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, 1e5, 4000.0));
    let mut state = CfdState::default();
    state.resize(mesh.n_cells_total());
    state.u.fill(u_ok);
    let bad = mesh.idx(2, 0, 0);
    state.u[bad].rho_e = -50.0;

    let mut scan = PositivityScan::new();
    assert!(scan_positivity(&mesh, &state, &air, 1, 0.0, &mut scan));
    let v = scan.violation().expect("tripwire must fire on negative internal energy");
    assert_eq!(v.ijk, [2, 0, 0]);
    assert!(v.p < 0.0, "expected negative pressure, got {}", v.p);
}

/// End-to-end smoke test: `EquilibriumAirPlugin::air()` runs cleanly with
/// viscous Navier-Stokes, `IsothermalWall`, and `PositivityTripwirePlugin`.
#[test]
fn equilibrium_air_viscous_isothermal_wall_app_runs() {
    let _mpi = cfd_test_harness::serialize_mpi();
    use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, IsothermalWall, SlipWall};
    use field_efvm_eos::EquilibriumAir;
    use field_core::BoundarySide;

    let air = EquilibriumAir::air();
    let t_init = 4000.0;
    let p_init = 1e5;
    let rho_init = air.density_from_p_t_eq(p_init, t_init);
    let u_init = air.prim_to_cons(&PrimVar::new(rho_init, 0.0, 0.0, 0.0, p_init, t_init));

    let mut bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall);
    bcs.set(BoundarySide::YLo, IsothermalWall::stationary(300.0));
    bcs.set(BoundarySide::YHi, IsothermalWall::stationary(4000.0));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 2,
            ny: 8,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.02, 0.02, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| u_init))
    .add_plugins(EquilibriumAirPlugin::air())
    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        viscous: true,
        fixed_dt: None,
    }))
    .add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());

    app.prepare();
    for _ in 0..9 {
        app.run();
    }

    let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
    assert!(!tw.0.tripped(), "positivity tripped: {:?}", tw.0.violation());
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let t_near_wall = air.temperature(&state.u[mesh.idx(0, 0, 0)]);
    assert!(
        t_near_wall < t_init && t_near_wall > 300.0,
        "expected cooling near 300 K isothermal wall, got T={t_near_wall}"
    );
}

fn run_with_guard(muscl: MusclPlugin<UniformMesh>, by_hand: bool) {
    let eos = IdealGas::air();
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
        .add_plugins(CfdStatePlugin::new(move |x| {
            let p = 1.0e5 * (1.0 + 0.1 * x[0]);
            eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, p, 0.0))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(muscl);
    if by_hand {
        app.add_resource(SlopeGuardStats::default());
        app.add_update_system(
            slope_positivity_guard_system::<UniformMesh>,
            MeshScheduleSet::PreFlux,
        );
    }
    app.prepare();
    app.run();
    assert_eq!(app.get_resource_ref::<SlopeGuardStats>().unwrap().calls, 1);
}

/// A guard added by hand would limit the slopes of the stage before.
#[test]
#[should_panic(expected = "call with_slope_guard() on the plugin")]
fn a_slope_guard_before_the_slopes_is_refused() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let muscl = MusclPlugin::hllc().with_reconstruction(ReconstructionConfig::unlimited());
    run_with_guard(muscl, true);
}

#[test]
fn the_slope_guard_of_the_plugin_runs_once_per_stage() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let muscl = MusclPlugin::hllc().with_reconstruction(ReconstructionConfig::unlimited());
    run_with_guard(muscl.with_slope_guard(), false);
}

#[test]
#[should_panic(expected = "PositivityClip limits the slopes already")]
fn the_slope_guard_of_the_plugin_refuses_the_default_clip() {
    let _mpi = cfd_test_harness::serialize_mpi();
    run_with_guard(MusclPlugin::hllc().with_slope_guard(), false);
}

/// Two guards for the same slopes are an error that says what to do.
#[test]
#[should_panic(expected = "either PositivityClip limits them already, or the flux is first order")]
fn the_older_slope_guard_refuses_the_default_clip() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let eos = IdealGas::air();
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg() })
        .add_plugins(CfdStatePlugin::new(move |_| {
            eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1.0e5, 0.0))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(MusclPlugin::<UniformMesh>::hllc());
    app.add_resource(SlopeGuardStats::default());
    app.add_update_system(slope_positivity_guard_system::<UniformMesh>, MeshScheduleSet::PreFlux);
    app.prepare();
    app.run();
}
