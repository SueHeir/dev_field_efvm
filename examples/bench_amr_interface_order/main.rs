//! **`bench_amr_interface_order` — does MUSCL reconstruction stay 2nd order
//! across a 2:1 coarse/fine AMR interface?**
//!
//! Every AMR result in this repository rests on the answer being yes, and until
//! this benchmark there was no evidence either way: `crates/test_cfd/tests/
//! p4est_muscl.rs` shows MUSCL on a forest conserves mass and is *less
//! dissipative* than the 1st-order flux, and `p4est_isentropic_vortex_order`
//! measures an order on a statically refined forest — but only for the
//! piecewise-constant path, whose design order is 1, so it cannot see a
//! reconstruction that has lost its second order at the seam.
//!
//! ## The exact solution
//!
//! A smooth density pulse at *constant pressure and constant velocity* is an
//! exact entropy (contact) wave of the compressible Euler equations: it advects
//! at the uniform velocity without changing shape. With `p ≡ p0`, `u ≡ (u0,0,0)`
//! and `ρ(x,t) = ρ0 + A·exp(-½((x - x0 - u0 t)/σ)²)`, continuity gives
//! `ρ_t + u0 ρ_x = 0` identically, the momentum equation reduces to `∇p = 0`, and
//! the energy equation reduces to `∇·u = 0` — all satisfied. This is the same
//! exact solution the already-validated uniform-grid gate
//! `examples/periodic_advected_pulse` uses (LeVeque, *Finite Volume Methods for
//! Hyperbolic Problems*, Cambridge 2002, doi:10.1017/CBO9780511791253, §3 linear
//! systems / contact discontinuities), which is deliberate: it lets the uniform
//! ladders here be sanity-checked against an existing gate instead of only
//! against themselves.
//!
//! It is *smooth*, which is the point. Sod-like cases cap every scheme at 1st
//! order and hide reconstruction defects behind the limiter.
//!
//! ## The three configurations
//!
//! All three are quasi-1D: the pulse varies in `x` only, so the mesh is one tree
//! thick in `y` and `z` and the solution stays `y`/`z`-invariant exactly
//! (reflecting slip walls on those four sides preserve the invariance; the `x`
//! faces are zero-gradient and the pulse never reaches them).
//!
//! | config | mesh | h |
//! |---|---|---|
//! | `uniform_fine`   | `2n` trees, level 0, no refinement | `L/2n` everywhere |
//! | `uniform_coarse` | `n` trees, level 0, no refinement  | `L/n` everywhere |
//! | `interface`      | `n` trees, level 0, everything with `x < x_seam` refined to level 1 | `L/2n` for `x<x_seam`, `L/n` for `x>x_seam` |
//!
//! `interface` therefore carries exactly one planar 2:1 seam, at `x = x_seam`,
//! **normal to the propagation direction** — the orientation that loads the
//! x-slope stencil hardest — and each coarse cell on it abuts four finer cells
//! (2×2 in `y`,`z`), which is the real `NeighborSet::Finer` path, not a
//! degenerate 1:1 one. The pulse starts at `x0 < x_seam` and ends at
//! `x0 + u0·t_final > x_seam`, so the smooth feature crosses the seam mid-run.
//!
//! The two uniform ladders bracket `interface`: they share its fine and coarse
//! spacings respectively, so an order loss in `interface` cannot be blamed on
//! the resolution. Running the *whole* matrix a second and third time with
//! reconstruction off (`first_order`) and with the more clipping limiter
//! (`muscl_minmod`) is what attributes an order loss to the **interface** rather
//! than to the scheme.
//!
//! ## Deliberate choices that make the measurement honest
//!
//! * **Errors are measured against the exact cell *average*,** by 5-point
//!   Gauss–Legendre quadrature in `x`, not against the centroid value. The
//!   centroid value differs from the cell average by `h²ρ''/24` — itself exactly
//!   `O(h²)`, i.e. the same order as the error under test. It would not destroy a
//!   2nd-order fit but it would put a floor under it, and the initial condition
//!   is seeded from the same cell averages so the two are consistent.
//! * **The timestep is `fixed_dt`, equal across the whole run** and chosen as
//!   `t_final / ceil(t_final / dt_ref)` with
//!   `dt_ref = cfl·h_min / (3(|u0| + c_max))` and `c_max = sqrt(γ p0/ρ0)`. So
//!   every ladder rung lands on *exactly* `t_final` with no final-step overshoot,
//!   and `dt ∝ h` as a convergence study requires. RK3 makes the remaining time
//!   error `O(h³)`, well below the `O(h²)` floor.
//!
//!   `dt_ref` is deliberately **not** read back from `cfl_generic_system` — the
//!   whole point of a fixed `dt` is that the convergence ladder does not inherit
//!   a state-dependent timestep. It is a *bound* on that system's choice, not a
//!   copy of it: for the cubic cells and uniform `u = (u0,0,0)` here,
//!   `cfl_generic_system`'s `inviscid_lambda` evaluates to `(|u0| + 3 c)/h`,
//!   whereas `dt_ref` is sized against `3(|u0| + c)/h`. At these constants that
//!   is 6.550/h against 4.550/h, so `dt_ref` is ≈1.44× **smaller** than the CFL
//!   limit the production system would allow — conservative, which costs run time
//!   and nothing else. (It was exactly equal before `main` unified the structured
//!   and forest CFL formulas in `bench_cfl_consistency`; this benchmark was
//!   rebased over that change and its measured L1 values are unaffected, because
//!   `fixed_dt` short-circuits `cfl_generic_system` before any of it runs.)
//! * **Rusanov everywhere**, matching the repo's existing generic forest path and
//!   `p4est_isentropic_vortex_order`. No flux-function variable is introduced.
//!
//! Pass bands are declared in `README.md` §3 and in `BANDS` below, and were
//! committed before this binary was first run against anything.
//!
//! ```text
//! P4EST_PREFIX=~/.local/p4est-validation \
//!   cargo run --release -p dev_field_efvm --bin bench_amr_interface_order \
//!   --features mpi_backend -- --max-secs 2400
//! ```
//!
//! **A FAIL here is the deliverable, not a bug to tune away** — the `first_order`
//! control misses a band declared before the first production run and the band
//! was deliberately not widened. The exit status is therefore NOT "non-zero if
//! any gated ladder leaves its band"; it is the *declared-failing-set contract*:
//! the reproduced non-PASS set of gated checks is diffed key for key against the
//! committed `expected_failures.txt`, exit 0 if and only if the two match
//! exactly, non-zero if any key appears, disappears or changes verdict. Exit 0
//! means **"DECLARED FAIL, reproduced (not passed)"** and the run says exactly
//! that; it never means PASS. That is what lets this benchmark sit inside
//! `validation/run.sh` (a `set -e` suite) while still going red on a silent
//! repair OR a silent regression. See `EXPECTED_FAILURES_FILE` below.

#[cfg(not(feature = "mpi_backend"))]
fn main() {
    eprintln!("bench_amr_interface_order needs the `mpi_backend` feature (it pulls field_p4est):");
    eprintln!(
        "  P4EST_PREFIX=<p4est install> cargo run --release -p dev_field_efvm \\\n     --bin bench_amr_interface_order --features mpi_backend"
    );
    std::process::exit(2);
}

#[cfg(feature = "mpi_backend")]
fn main() {
    bench::main()
}

#[cfg(feature = "mpi_backend")]
mod bench {
    use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
    use cfd_eos::{Eos, EosResource, IdealGas};
    use cfd_solver::{
        CfdCorePlugin, FluxPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
        SolverState,
    };
    use cfd_state::{CfdState, ConsVar, PrimVar};
    use field_core::{
        AdaptiveMesh, BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, Vec3,
    };
    use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
    use grass_app::prelude::*;
    use std::fmt::Write as _;
    use std::sync::{Arc, Mutex};
    use std::time::Instant;

    // ─── Two local capability plugins ────────────────────────────────────────
    //
    // `field_core` ships a `UniformMeshPlugin` that provides the `"mesh"`
    // capability, but there is no equivalent for a p4est forest, so a forest app
    // cannot currently satisfy the plugin contract and the repo's existing forest
    // cases (`p4est_multirank`, `test_cfd/tests/p4est_*`) all hand-wire their
    // systems with `add_update_system` instead. This example keeps the contract
    // by declaring the capability locally; see the PROMOTE followup in the README.

    /// Installs a prebuilt [`ForestMesh`] as the app's mesh resource and declares
    /// the `"mesh"` capability that `CfdCorePlugin`, `BoundaryPlugin` and the flux
    /// plugins require.
    struct ForestMeshPlugin(Mutex<Option<ForestMesh>>);

    impl ForestMeshPlugin {
        fn new(mesh: ForestMesh) -> Self {
            Self(Mutex::new(Some(mesh)))
        }
    }

    impl Plugin for ForestMeshPlugin {
        fn build(&self, app: &mut App) {
            let mesh = self.0.lock().expect("mesh lock").take().expect("ForestMeshPlugin built twice");
            app.add_resource(mesh);
        }
        fn provides(&self) -> Vec<&str> {
            vec!["mesh"]
        }
    }

    /// The `"eos"` capability with the *nondimensional* gas this exact solution is
    /// written in (rho0 = p0 = 1, r_gas = 1), rather than `IdealGasPlugin`'s air.
    struct NondimGasPlugin;

    impl Plugin for NondimGasPlugin {
        fn build(&self, app: &mut App) {
            app.add_resource(eos());
            app.add_resource(EosResource(Arc::new(eos())));
            app.add_resource(cfd_eos::Viscosity::default()); // unused: inviscid run
        }
        fn provides(&self) -> Vec<&str> {
            vec!["eos"]
        }
    }

    // ─── Problem definition (fixed; not a tunable) ───────────────────────────

    /// Domain side in x. y and z are one tree thick, sized so cells stay cubic.
    const L: f64 = 1.0;
    /// Ratio of specific heats.
    const GAMMA: f64 = 1.4;
    /// Ambient (nondimensional) density and pressure. `r_gas = 1`.
    const RHO0: f64 = 1.0;
    const P0: f64 = 1.0;
    /// Pulse amplitude, width, start centre, advection speed, end time.
    /// `x0 + U0·T_FINAL = 0.75 > X_SEAM`, and `x0 - 5σ = 0 = xmin` while
    /// `0.75 + 5σ = 1.0 = xmax`, so the pulse tail at either x boundary is
    /// `A·exp(-12.5) = 9.2e-7` — the zero-gradient faces see an essentially
    /// ambient state at every time in the run.
    const AMP: f64 = 0.25;
    const SIGMA: f64 = 0.05;
    const X0: f64 = 0.25;
    const U0: f64 = 1.0;
    const T_FINAL: f64 = 0.5;
    /// The single 2:1 seam in the `interface` configuration, dead centre of the
    /// pulse's path so the feature crosses it at t = T_FINAL/2.
    const X_SEAM: f64 = 0.5;
    /// CFL used to size the (then fixed) timestep.
    const CFL: f64 = 0.4;
    /// Coarse-side base resolutions — the four-rung ladder. This is THE ladder
    /// the gate is declared against.
    const LADDER: [i32; 4] = [64, 128, 256, 512];
    /// Two extra rungs run for the `first_order` control only, under
    /// `--fo-extra`, and reported as a **labelled diagnostic that is not part of
    /// the gate**: the 1st-order ladder above is far from asymptotic (Rusanov on a
    /// contact wave is very diffusive, and sigma/h starts at 3.2), so the
    /// pre-declared [0.80, 1.25] band can fail on resolution alone. Extending the
    /// control is the evidence for *why* it failed; the declared 4-rung verdict
    /// stands exactly as measured and is not replaced.
    const LADDER_FO_EXTRA: [i32; 2] = [1024, 2048];
    /// Half-width, in *coarse* cells, of the band around `X_SEAM` whose Linf
    /// error is reported separately to localise where an error lives.
    const SEAM_BAND_COARSE_CELLS: f64 = 2.0;

    fn eos() -> IdealGas {
        IdealGas { gamma: GAMMA, r_gas: 1.0 }
    }

    /// Exact density of the entropy wave at time `t`, position `x`.
    fn rho_exact(t: f64, x: f64) -> f64 {
        let d = x - (X0 + U0 * t);
        RHO0 + AMP * (-0.5 * (d / SIGMA).powi(2)).exp()
    }

    /// Exact **cell average** of the density over `[xc - hx/2, xc + hx/2]`, by
    /// 5-point Gauss–Legendre in x (the solution is x-only, so a 1-D rule gives
    /// the exact 3-D cell average). 5 points integrate a degree-9 polynomial
    /// exactly; for this Gaussian at σ/h ≥ 3 the quadrature error is far below
    /// every L1 reported here.
    fn rho_exact_avg(t: f64, xc: f64, hx: f64) -> f64 {
        const XI: [f64; 5] = [
            -0.906_179_845_938_664_0,
            -0.538_469_310_105_683_1,
            0.0,
            0.538_469_310_105_683_1,
            0.906_179_845_938_664_0,
        ];
        const W: [f64; 5] = [
            0.236_926_885_056_189_1,
            0.478_628_670_499_366_5,
            0.568_888_888_888_888_9,
            0.478_628_670_499_366_5,
            0.236_926_885_056_189_1,
        ];
        let mut s = 0.0;
        for k in 0..5 {
            s += W[k] * rho_exact(t, xc + 0.5 * hx * XI[k]);
        }
        0.5 * s
    }

    /// Conserved state from a density, at the wave's constant p and u.
    fn cons_from_rho(rho: f64) -> ConsVar {
        // ρ, ρu, ρE are all affine in ρ at constant (u, p), so the conserved
        // cell average built from the exact ρ average IS the exact conserved
        // cell average — no extra quadrature needed per component.
        eos().prim_to_cons(&PrimVar::new(rho, U0, 0.0, 0.0, P0, P0 / rho))
    }

    // ─── Configurations and schemes ──────────────────────────────────────────

    #[derive(Clone, Copy, PartialEq, Eq, Debug)]
    enum Config {
        UniformFine,
        UniformCoarse,
        Interface,
    }

    impl Config {
        fn name(self) -> &'static str {
            match self {
                Config::UniformFine => "uniform_fine",
                Config::UniformCoarse => "uniform_coarse",
                Config::Interface => "interface",
            }
        }
        fn all() -> [Config; 3] {
            [Config::UniformFine, Config::UniformCoarse, Config::Interface]
        }
    }

    #[derive(Clone, Copy, PartialEq, Eq, Debug)]
    enum Scheme {
        FirstOrder,
        MusclMinmod,
        MusclMc,
    }

    impl Scheme {
        fn name(self) -> &'static str {
            match self {
                Scheme::FirstOrder => "first_order",
                Scheme::MusclMinmod => "muscl_minmod",
                Scheme::MusclMc => "muscl_mc",
            }
        }
        fn all() -> [Scheme; 3] {
            [Scheme::FirstOrder, Scheme::MusclMinmod, Scheme::MusclMc]
        }
    }

    /// A gated band on the fitted order of one (config, scheme) ladder.
    /// `None` means *reported, not gated* — see README §3 for why.
    struct Band {
        scheme: Scheme,
        design: f64,
        lo: f64,
        hi: f64,
    }

    /// **Declared before the first production run; never widened.**
    ///
    /// * `first_order` — piecewise-constant Rusanov. Design order 1.0, band
    ///   [0.80, 1.25]. This is the control: it must come out ≈1 in *all three*
    ///   configurations, which is what proves the seam is not simply broken and
    ///   that an order loss seen only under MUSCL is a reconstruction loss.
    /// * `muscl_mc` — MUSCL with van Leer's monotonized-central limiter. Design
    ///   order **2.0**, band [1.80, 2.30]. This is the claim under test. The
    ///   lower edge matches the repo's existing uniform-grid MUSCL order gate
    ///   (`isentropic_vortex_muscl_convergence`, gate `>= 1.8`, measured 2.064).
    ///   A fitted order near 1 in the `interface` configuration is **recorded as
    ///   a FAIL** and is the finding this benchmark exists to produce.
    /// * `muscl_minmod` — **reported, not gated.** `cfd_solver`'s own
    ///   documentation states minmod zeroes the slope at every smooth extremum
    ///   and so degrades the formal 2nd order to ≈1.6 in L1 on smooth flow.
    ///   There is no clean design order to gate against, so it is carried as
    ///   supporting evidence (it must not be *better* than `muscl_mc`), not as a
    ///   pass/fail.
    const BANDS: [Band; 3] = [
        Band { scheme: Scheme::FirstOrder, design: 1.0, lo: 0.80, hi: 1.25 },
        Band { scheme: Scheme::MusclMc, design: 2.0, lo: 1.80, hi: 2.30 },
        // Reported only: lo > hi marks "not gated".
        Band { scheme: Scheme::MusclMinmod, design: f64::NAN, lo: 1.0, hi: 0.0 },
    ];

    fn band_for(s: Scheme) -> &'static Band {
        BANDS.iter().find(|b| b.scheme == s).expect("every scheme has a band row")
    }

    fn is_gated(b: &Band) -> bool {
        b.lo <= b.hi
    }

    // ─── The declared-failing-set contract ───────────────────────────────────
    //
    // This benchmark's recorded result CONTAINS a FAIL — the `first_order`
    // control misses a band that was declared before the first production run
    // and was deliberately not widened — and for a long time that fact alone
    // kept it out of `validation/run.sh`: exiting non-zero on its own
    // deliverable would wedge a `set -e` suite permanently red, and exiting zero
    // unconditionally would let a silent repair OR a silent regression slip past
    // under an "ALL VALIDATIONS PASSED" banner.
    //
    // The way out is to gate the *set of failures* rather than the absence of
    // failures. `EXPECTED_FAILURES_FILE` commits, keyed per gated check, exactly
    // which checks are known to be out of band and with what verdict word. At
    // the end of a run the reproduced non-PASS set is diffed against that file
    // KEY FOR KEY: identical sets exit 0 and report
    // "DECLARED FAIL, reproduced (not passed)"; a key that appears, disappears
    // or changes verdict exits non-zero.
    //
    // Exit 0 therefore means "the recorded result reproduced", never "passed",
    // and the printed word says so. No band, no measured order and no physics is
    // touched by any of this — a number that moves is the finding, and this is
    // what makes a moved number impossible to miss.
    const EXPECTED_FAILURES_FILE: &str = "examples/bench_amr_interface_order/expected_failures.txt";

    /// One line of the declared-failing-set file: `<key> <verdict>`.
    ///
    /// Returns the declared `(key, verdict)` pairs in file order, or a human
    /// error string. Blank lines and `#` comments are skipped. A duplicate key
    /// is an error rather than a last-one-wins, because two lines disagreeing
    /// about the same check is exactly the ambiguity this file exists to remove.
    fn parse_expected_failures(text: &str) -> Result<Vec<(String, String)>, String> {
        let mut out: Vec<(String, String)> = Vec::new();
        for (lineno, raw) in text.lines().enumerate() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            let mut it = line.split_whitespace();
            let key = it.next().expect("non-empty line has a first token").to_string();
            let verdict = match it.next() {
                Some(v) => v.to_string(),
                None => {
                    return Err(format!(
                        "{EXPECTED_FAILURES_FILE}:{}: {line:?} has a key but no verdict word \
                         (expected `<key> <verdict>`)",
                        lineno + 1
                    ))
                }
            };
            if let Some(extra) = it.next() {
                return Err(format!(
                    "{EXPECTED_FAILURES_FILE}:{}: {line:?} has a third token {extra:?}; the \
                     format is exactly `<key> <verdict>`",
                    lineno + 1
                ));
            }
            if out.iter().any(|(k, _)| *k == key) {
                return Err(format!(
                    "{EXPECTED_FAILURES_FILE}:{}: duplicate key {key:?}",
                    lineno + 1
                ));
            }
            out.push((key, verdict));
        }
        Ok(out)
    }

    /// The key a gated check is addressed by, in this file, in
    /// `out/json/results.json`'s `ladders_by_key` block and in `sweep.py`.
    fn check_key(scheme: Scheme, config: Config) -> String {
        format!("{}_{}", scheme.name(), config.name())
    }

    // ─── One run ─────────────────────────────────────────────────────────────

    struct Case {
        config: Config,
        scheme: Scheme,
        n: i32,
        /// Smallest cell edge on the mesh.
        h_min: f64,
        /// Largest cell edge on the mesh.
        h_max: f64,
        n_cells: usize,
        /// Leaf counts at (level 0, level 1) — proves `interface` really is mixed.
        levels: (usize, usize),
        n_coarse_fine_faces: usize,
        /// Volume-weighted mesh-average L1 density error vs the exact cell average.
        l1: f64,
        /// Max |ρ - ρ̄_exact| over owned cells.
        linf: f64,
        /// Same, restricted to cells within SEAM_BAND_COARSE_CELLS coarse cells
        /// of X_SEAM — where a seam-localised error has to show up.
        linf_seam: f64,
        /// Max |ρ - ρ0| over cells more than 6σ from the pulse centre: an upper
        /// bound on how much the zero-gradient x faces contaminated the answer.
        far_field: f64,
        /// The same L1 and seam-band Linf, taken at t = T_FINAL/2 — the instant the
        /// pulse centre sits exactly ON the seam. `linf_seam_mid` is the LOCAL
        /// accuracy of the reconstruction at the coarse/fine interface, which the
        /// end-of-run norms cannot see: by T_FINAL the pulse has moved past.
        l1_mid: f64,
        linf_seam_mid: f64,
        steps: usize,
        dt: f64,
        secs: f64,
        /// (x, hx, rho_num, rho_exact_avg, level) per owned cell, finest rung only.
        profile: Vec<(f64, f64, f64, f64, u8)>,
    }

    /// Build the forest for one configuration at coarse-base resolution `n`.
    fn build_mesh(config: Config, n: i32) -> ForestMesh {
        // Cells must stay cubic: tree extent equal on all three axes. One tree in
        // y and z, `trees` trees in x, so the y/z extent is L/trees.
        let trees = match config {
            Config::UniformFine => 2 * n,
            Config::UniformCoarse | Config::Interface => n,
        };
        let e = L / trees as f64;
        let layout = ForestLayout {
            trees_x: trees,
            trees_y: 1,
            trees_z: 1,
            xmin: 0.0,
            xmax: L,
            ymin: 0.0,
            ymax: e,
            zmin: 0.0,
            zmax: e,
            min_level: 0,
        };
        let mut grid = ForestGrid::new(layout).expect("p4est forest (is P4EST_PREFIX set?)");
        match config {
            // A no-op refine: nothing matches the criterion, but the balance +
            // partition + face-neighbour mesh build still run, which is what
            // `ForestMesh::new` requires.
            Config::UniformFine | Config::UniformCoarse => grid.refine(0, |_, _, _, _| false),
            // One planar 2:1 seam at X_SEAM, normal to the flow.
            Config::Interface => grid.refine(1, |cx, _cy, _cz, _h| cx < X_SEAM),
        }
        ForestMesh::new(grid)
    }

    /// Mesh-average L1, global Linf, seam-band Linf and far-field drift of the
    /// density against the exact cell average at time `t`.
    struct Measure {
        l1: f64,
        linf: f64,
        linf_seam: f64,
        far_field: f64,
        profile: Vec<(f64, f64, f64, f64, u8)>,
    }

    fn measure(
        m: &ForestMesh,
        state: &CfdState,
        t: f64,
        h_max: f64,
        want_profile: bool,
    ) -> Measure {
        let seam_half = SEAM_BAND_COARSE_CELLS * h_max;
        let x_pulse = X0 + U0 * t;
        let (mut num, mut vol) = (0.0, 0.0);
        let (mut linf, mut linf_seam, mut far) = (0.0f64, 0.0f64, 0.0f64);
        let mut profile = Vec::new();
        for c in 0..m.n_cells_total() {
            if !m.is_local_cell(c) {
                continue;
            }
            let xc = m.cell_centroid(c)[0];
            let hx = m.cell_size_at(c)[0];
            let exact = rho_exact_avg(t, xc, hx);
            let rho = state.u[c].rho;
            let e = (rho - exact).abs();
            let cv = m.cell_volume(c);
            num += e * cv;
            vol += cv;
            linf = linf.max(e);
            if (xc - X_SEAM).abs() < seam_half {
                linf_seam = linf_seam.max(e);
            }
            if (xc - x_pulse).abs() > 6.0 * SIGMA {
                far = far.max((rho - RHO0).abs());
            }
            if want_profile {
                profile.push((xc, hx, rho, exact, m.cell_level(c)));
            }
        }
        profile.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        Measure { l1: num / vol, linf, linf_seam, far_field: far, profile }
    }

    fn run_case(config: Config, scheme: Scheme, n: i32, want_profile: bool) -> Case {
        let t_start = Instant::now();
        let mesh = build_mesh(config, n);

        // Mesh metrology, read before the mesh moves into the App.
        let (mut h_min, mut h_max) = (f64::INFINITY, 0.0f64);
        let mut n_cells = 0usize;
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) {
                continue;
            }
            n_cells += 1;
            let hx = mesh.cell_size_at(c)[0];
            h_min = h_min.min(hx);
            h_max = h_max.max(hx);
        }
        let levels = mesh.level_counts();
        let mut n_cf = 0usize;
        mesh.for_each_coarse_fine_face(&mut |_| n_cf += 1);

        // A fixed, h-proportional timestep that lands exactly on T_FINAL. Sized
        // against lambda = 3(|u| + c)/h with c = sqrt(gamma p / rho) <=
        // sqrt(gamma p0 / rho0) -- a conservative BOUND on what
        // `cfl_generic_system` would choose (its `inviscid_lambda` gives
        // (|u0| + 3c)/h for these cubic cells and this uniform velocity, i.e. a
        // 1.44x larger dt), deliberately not read back from it: a convergence
        // ladder must not inherit a state-dependent timestep. See the module doc.
        let c_max = (GAMMA * P0 / RHO0).sqrt();
        let dt_cfl = CFL * h_min / (3.0 * (U0.abs() + c_max));
        // Even, so t = T_FINAL/2 lands exactly on a completed step and the
        // mid-run snapshot is taken with the pulse centre exactly on the seam.
        let mut steps = (T_FINAL / dt_cfl).ceil() as usize;
        steps += steps % 2;
        let dt = T_FINAL / steps as f64;

        let ic = |_x: Vec3| cons_from_rho(RHO0); // overwritten below with cell averages
        let bcs = BoundaryRegistry::default() // x: zero-gradient (SupersonicOutflow)
            .with(BoundarySide::YLo, SlipWall)
            .with(BoundarySide::YHi, SlipWall)
            .with(BoundarySide::ZLo, SlipWall)
            .with(BoundarySide::ZHi, SlipWall);

        let mut app = App::new();
        app.add_plugins(CommPlugin);
        app.add_plugins(FieldRegistryPlugin);
        app.add_plugins(ForestMeshPlugin::new(mesh));
        app.add_plugins(NondimGasPlugin);
        app.add_plugins(BoundaryPlugin::<ForestMesh>::new(bcs));
        match scheme {
            Scheme::FirstOrder => {
                app.add_plugins(FluxPlugin::<ForestMesh>::rusanov());
            }
            Scheme::MusclMinmod => {
                app.add_plugins(
                    MusclPlugin::<ForestMesh>::rusanov().with_limiter(SlopeLimiter::Minmod),
                );
            }
            Scheme::MusclMc => {
                app.add_plugins(
                    MusclPlugin::<ForestMesh>::rusanov()
                        .with_limiter(SlopeLimiter::MonotonizedCentral),
                );
            }
        }
        app.add_plugins(IntegratorPlugin::rk3());
        // No reconstruction setting here: spatial order is the `match scheme`
        // above, i.e. WHICH flux plugin is added. `SolverConfig` used to carry a
        // `muscl: bool` as well, which this benchmark set and which nothing read
        // -- deleted from cfd_solver on 2026-12-05, with `deny_unknown_fields`
        // added so a config asking for it now fails loudly. Dropping it here
        // cannot move these numbers, and the re-run confirms it did not.
        app.add_plugins(CfdCorePlugin::<ForestMesh>::new(
            SolverConfig { cfl: CFL, fixed_dt: Some(dt), viscous: false },
            ic,
        ));
        app.prepare();

        // Seed from the exact *cell averages* at t = 0, consistent with how the
        // error is measured at t = T_FINAL.
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let m = app.get_resource_ref::<ForestMesh>().unwrap();
            let mut s = reg.get_mut::<CfdState>().unwrap();
            for c in 0..m.n_cells_total() {
                let xc = m.cell_centroid(c)[0];
                let hx = m.cell_size_at(c)[0];
                s.u[c] = cons_from_rho(rho_exact_avg(0.0, xc, hx));
            }
        }

        // RK3: three app.run() calls per completed step. Snapshot at the halfway
        // point, where the pulse centre is exactly on the seam.
        for _ in 0..(3 * (steps / 2)) {
            app.run();
        }
        let (l1_mid, linf_seam_mid) = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let m = app.get_resource_ref::<ForestMesh>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            assert!(
                (t - 0.5 * T_FINAL).abs() < 1e-12 * T_FINAL,
                "mid snapshot landed at t={t}, not T_FINAL/2",
            );
            let mm = measure(&m, &state, t, h_max, false);
            (mm.l1, mm.linf_seam)
        };
        for _ in 0..(3 * (steps - steps / 2)) {
            app.run();
        }

        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let m = app.get_resource_ref::<ForestMesh>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        assert!(
            (t - T_FINAL).abs() < 1e-12 * T_FINAL.max(1.0),
            "{}/{}/N={n}: landed at t={t}, not T_FINAL={T_FINAL}",
            config.name(),
            scheme.name(),
        );
        assert!(
            state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
            "{}/{}/N={n} went non-physical",
            config.name(),
            scheme.name(),
        );

        let fin = measure(&m, &state, T_FINAL, h_max, want_profile);

        Case {
            config,
            scheme,
            n,
            h_min,
            h_max,
            n_cells,
            levels,
            n_coarse_fine_faces: n_cf,
            l1: fin.l1,
            linf: fin.linf,
            linf_seam: fin.linf_seam,
            far_field: fin.far_field,
            l1_mid,
            linf_seam_mid,
            steps,
            dt,
            secs: t_start.elapsed().as_secs_f64(),
            profile: fin.profile,
        }
    }

    // ─── Order fitting ───────────────────────────────────────────────────────

    /// Least-squares slope of `ln(err)` against `ln(n)`, negated: the fitted
    /// convergence order. `err ~ h^p = (1/n)^p`.
    fn fitted_order(ns: &[i32], errs: &[f64]) -> f64 {
        let xs: Vec<f64> = ns.iter().map(|&n| (n as f64).ln()).collect();
        let ys: Vec<f64> = errs.iter().map(|&e| e.ln()).collect();
        let m = xs.len() as f64;
        let sx: f64 = xs.iter().sum();
        let sy: f64 = ys.iter().sum();
        let sxx: f64 = xs.iter().map(|x| x * x).sum();
        let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| x * y).sum();
        -(m * sxy - sx * sy) / (m * sxx - sx * sx)
    }

    // ─── Driver ──────────────────────────────────────────────────────────────

    const OUT_DIR: &str = "examples/bench_amr_interface_order/out";

    fn json_escape(s: &str) -> String {
        s.replace('\\', "\\\\").replace('"', "\\\"")
    }

    pub fn main() {
        let args: Vec<String> = std::env::args().skip(1).collect();
        let mut max_secs = 2400.0f64;
        let mut fo_extra = false;
        let mut i = 0;
        while i < args.len() {
            match args[i].as_str() {
                "--max-secs" => {
                    max_secs = args[i + 1].parse().expect("--max-secs <seconds>");
                    i += 2;
                }
                "--fo-extra" => {
                    fo_extra = true;
                    i += 1;
                }
                a => panic!("unknown argument {a:?} (--max-secs <seconds> | --fo-extra)"),
            }
        }

        println!("bench_amr_interface_order — MUSCL order across a 2:1 coarse/fine seam");
        println!(
            "  exact entropy wave: rho0={RHO0}, p0={P0}, gamma={GAMMA}, A={AMP}, sigma={SIGMA}, \
             x0={X0}, u0={U0}, t_final={T_FINAL}"
        );
        println!("  seam at x={X_SEAM}; flux=Rusanov; integrator=RK3; cfl={CFL} (then fixed dt)");
        println!("  ladder (coarse-side base resolution n): {LADDER:?}");
        println!();

        let t0 = Instant::now();
        let mut cases: Vec<Case> = Vec::new();
        let mut withheld: Vec<String> = Vec::new();

        'outer: for scheme in Scheme::all() {
            for config in Config::all() {
                for (k, &n) in LADDER.iter().enumerate() {
                    if t0.elapsed().as_secs_f64() > max_secs {
                        withheld.push(format!("{}/{}/N={n}", config.name(), scheme.name()));
                        // Keep enumerating so the WITHHELD list is complete, but
                        // run nothing more.
                        for &nn in LADDER.iter().skip(k + 1) {
                            withheld.push(format!("{}/{}/N={nn}", config.name(), scheme.name()));
                        }
                        continue;
                    }
                    let want_profile = k == LADDER.len() - 1;
                    let c = run_case(config, scheme, n, want_profile);
                    println!(
                        "  {:<14} {:<13} n={:<4}  cells={:<7} h=[{:.3e},{:.3e}] lv0/lv1={}/{} \
                         cf={:<4} steps={:<6} L1={:.6e} Linf={:.3e} Linf_seam={:.3e} far={:.2e} \
                         | mid L1={:.4e} Linf_seam={:.4e} ({:.1}s)",
                        c.config.name(),
                        c.scheme.name(),
                        c.n,
                        c.n_cells,
                        c.h_min,
                        c.h_max,
                        c.levels.0,
                        c.levels.1,
                        c.n_coarse_fine_faces,
                        c.steps,
                        c.l1,
                        c.linf,
                        c.linf_seam,
                        c.far_field,
                        c.l1_mid,
                        c.linf_seam_mid,
                        c.secs,
                    );
                    cases.push(c);
                    if t0.elapsed().as_secs_f64() > max_secs {
                        continue 'outer;
                    }
                }
            }
        }

        // Re-collect anything never run (the loop above only records forward).
        let mut missing = Vec::new();
        for scheme in Scheme::all() {
            for config in Config::all() {
                for &n in LADDER.iter() {
                    if !cases.iter().any(|c| c.config == config && c.scheme == scheme && c.n == n) {
                        missing.push(format!("{}/{}/N={n}", config.name(), scheme.name()));
                    }
                }
            }
        }
        withheld = missing;

        // ── Ladders, orders, verdicts ───────────────────────────────────────
        println!();
        println!("ladder fits (L1 of density vs the exact cell average, at t = {T_FINAL})");
        println!(
            "  {:<13} {:<14} {:>10} {:>10} {:>10} {:>10}  {:>7} {:>7}  verdict",
            "scheme", "config", "L1(n0)", "L1(n1)", "L1(n2)", "L1(n3)", "fitted", "fine2"
        );

        let mut any_fail = false;
        let mut n_gated = 0usize;
        let mut rows = Vec::new();
        // Every GATED check's verdict, keyed the same way `ladders_by_key` keys
        // it. Collected independently of `rows` because a ladder with fewer than
        // two rungs never reaches `rows` at all, and a declared failure that
        // vanished because its ladder did not run is precisely the kind of
        // silent disappearance the contract below has to catch.
        let mut gated_verdicts: Vec<(String, String)> = Vec::new();
        for scheme in Scheme::all() {
            let band = band_for(scheme);
            for config in Config::all() {
                let mut ns = Vec::new();
                let mut errs = Vec::new();
                for &n in LADDER.iter() {
                    if let Some(c) =
                        cases.iter().find(|c| c.config == config && c.scheme == scheme && c.n == n)
                    {
                        ns.push(n);
                        errs.push(c.l1);
                    }
                }
                if ns.len() < 2 {
                    println!(
                        "  {:<13} {:<14} {:>62}  WITHHELD (fewer than 2 rungs ran)",
                        scheme.name(),
                        config.name(),
                        ""
                    );
                    if is_gated(band) {
                        gated_verdicts.push((check_key(scheme, config), "WITHHELD".to_string()));
                    }
                    continue;
                }
                let order = fitted_order(&ns, &errs);
                let finest_pair = (errs[errs.len() - 2] / errs[errs.len() - 1]).log2();
                let monotone = errs.windows(2).all(|w| w[1] < w[0]);
                let incomplete = ns.len() < LADDER.len();
                let verdict = if !is_gated(band) {
                    "reported".to_string()
                } else if incomplete {
                    "WITHHELD".to_string()
                } else {
                    n_gated += 1;
                    let ok = monotone && order >= band.lo && order <= band.hi;
                    if !ok {
                        any_fail = true;
                    }
                    if ok { "PASS".to_string() } else { "FAIL".to_string() }
                };
                let mut cells = String::new();
                for k in 0..LADDER.len() {
                    if k < errs.len() {
                        let _ = write!(cells, " {:>10.4e}", errs[k]);
                    } else {
                        let _ = write!(cells, " {:>10}", "-");
                    }
                }
                println!(
                    "  {:<13} {:<14}{}  {:>7.3} {:>7.3}  {}{}",
                    scheme.name(),
                    config.name(),
                    cells,
                    order,
                    finest_pair,
                    verdict,
                    if is_gated(band) {
                        format!(" (design {} in [{}, {}])", band.design, band.lo, band.hi)
                    } else {
                        " (not gated: minmod has no clean design order on smooth flow)".to_string()
                    },
                );
                if is_gated(band) {
                    gated_verdicts.push((check_key(scheme, config), verdict.clone()));
                }
                rows.push((scheme, config, order, finest_pair, monotone, verdict));
            }
        }

        // ── Where the error lives ───────────────────────────────────────────
        println!();
        println!("seam localisation at the finest rung (n = {})", LADDER[LADDER.len() - 1]);
        println!(
            "  {:<13} {:<14} {:>11} {:>11} {:>11} {:>9}",
            "scheme", "config", "Linf", "Linf_seam", "ratio", "far_field"
        );
        for scheme in Scheme::all() {
            for config in Config::all() {
                if let Some(c) = cases
                    .iter()
                    .find(|c| c.config == config && c.scheme == scheme && c.n == *LADDER.last().unwrap())
                {
                    println!(
                        "  {:<13} {:<14} {:>11.4e} {:>11.4e} {:>11.3} {:>9.2e}",
                        scheme.name(),
                        config.name(),
                        c.linf,
                        c.linf_seam,
                        if c.linf > 0.0 { c.linf_seam / c.linf } else { f64::NAN },
                        c.far_field,
                    );
                }
            }
        }

        // ── Local order AT the seam, while the pulse is on it ───────────────
        //
        // Declared before this metric was first measured, and deliberately NOT
        // gated: it is a new L-infinity diagnostic whose noise properties are not
        // characterised here, and inventing a band for it after seeing the numbers
        // would be fitting the band to the result. The discrimination rule stated
        // in advance is:
        //
        //   order(Linf_seam_mid) ~ 2  =>  the reconstruction keeps its 2nd order
        //                                 LOCALLY at the 2:1 seam;
        //   order(Linf_seam_mid) ~ 1  =>  it degrades locally, and a 2nd-order
        //                                 global L1 would then be a measure effect
        //                                 (the seam is a codim-1 set) rather than
        //                                 local accuracy.
        //
        // `cfd_solver`'s own MusclSlopes doc comment asserts the second case
        // ("at a coarse/fine seam it degrades toward 1st-order"), so this is the
        // measurement that speaks to that claim directly.
        println!();
        println!(
            "LOCAL order at the seam: Linf over |x - {X_SEAM}| < {SEAM_BAND_COARSE_CELLS} coarse \
             cells, at t = {} (pulse centre ON the seam)",
            0.5 * T_FINAL
        );
        println!("  (reported, NOT gated — see the comment above this table in main.rs)");
        println!(
            "  {:<13} {:<14} {:>11} {:>11} {:>11} {:>11}  {:>7}",
            "scheme", "config", "n0", "n1", "n2", "n3", "fitted"
        );
        let mut seam_rows = Vec::new();
        for scheme in Scheme::all() {
            for config in Config::all() {
                let mut ns = Vec::new();
                let mut errs = Vec::new();
                for &n in LADDER.iter() {
                    if let Some(c) =
                        cases.iter().find(|c| c.config == config && c.scheme == scheme && c.n == n)
                    {
                        ns.push(n);
                        errs.push(c.linf_seam_mid);
                    }
                }
                if ns.len() < 2 {
                    continue;
                }
                let order = fitted_order(&ns, &errs);
                let mut cells = String::new();
                for k in 0..LADDER.len() {
                    if k < errs.len() {
                        let _ = write!(cells, " {:>11.4e}", errs[k]);
                    } else {
                        let _ = write!(cells, " {:>11}", "-");
                    }
                }
                println!(
                    "  {:<13} {:<14}{}  {:>7.3}",
                    scheme.name(),
                    config.name(),
                    cells,
                    order
                );
                seam_rows.push((scheme, config, order));
            }
        }

        // ── first_order control, diagnostic extension ───────────────────────
        let mut fo_rows: Vec<(Config, Vec<i32>, Vec<f64>, f64)> = Vec::new();
        if fo_extra {
            println!();
            println!(
                "first_order control, ladder extended to {LADDER_FO_EXTRA:?} — DIAGNOSTIC ONLY, \
                 not part of the gate"
            );
            println!("  (the gated 4-rung first_order verdicts above stand exactly as measured)");
            for config in Config::all() {
                let mut ns: Vec<i32> = LADDER.to_vec();
                let mut errs: Vec<f64> = Vec::new();
                for &n in LADDER.iter() {
                    match cases
                        .iter()
                        .find(|c| c.config == config && c.scheme == Scheme::FirstOrder && c.n == n)
                    {
                        Some(c) => errs.push(c.l1),
                        None => {
                            errs.clear();
                            break;
                        }
                    }
                }
                if errs.is_empty() {
                    println!("  {:<14} WITHHELD (base ladder incomplete)", config.name());
                    continue;
                }
                for &n in LADDER_FO_EXTRA.iter() {
                    if t0.elapsed().as_secs_f64() > max_secs {
                        withheld.push(format!("{}/first_order/N={n} (diagnostic)", config.name()));
                        continue;
                    }
                    let c = run_case(config, Scheme::FirstOrder, n, false);
                    println!(
                        "    {:<14} n={:<5} cells={:<7} steps={:<7} L1={:.6e} ({:.1}s)",
                        config.name(),
                        c.n,
                        c.n_cells,
                        c.steps,
                        c.l1,
                        c.secs
                    );
                    ns.push(c.n);
                    errs.push(c.l1);
                    cases.push(c);
                }
                let order = fitted_order(&ns, &errs);
                let pair: Vec<String> = errs
                    .windows(2)
                    .map(|w| format!("{:.3}", (w[0] / w[1]).log2()))
                    .collect();
                println!(
                    "  {:<14} n={:?}  fitted order over all rungs = {:.3}; successive-pair orders \
                     = [{}]",
                    config.name(),
                    ns,
                    order,
                    pair.join(", ")
                );
                fo_rows.push((config, ns, errs, order));
            }
        }

        // ── The declared-failing-set contract ───────────────────────────────
        //
        // Diff the reproduced non-PASS set of GATED checks against the committed
        // declaration, key for key. See `EXPECTED_FAILURES_FILE` above for why
        // this and not "exit non-zero on any FAIL".
        let expected_text = match std::fs::read_to_string(EXPECTED_FAILURES_FILE) {
            Ok(t) => t,
            Err(e) => {
                eprintln!(
                    "cannot read the declared failing set {EXPECTED_FAILURES_FILE}: {e}\n\
                     That file IS the gate: without it there is nothing to diff the reproduced\n\
                     verdicts against, so this is a hard error and not a pass. Run from the\n\
                     workspace root."
                );
                std::process::exit(2);
            }
        };
        let expected = match parse_expected_failures(&expected_text) {
            Ok(v) => v,
            Err(msg) => {
                eprintln!("{msg}");
                std::process::exit(2);
            }
        };
        let reproduced: Vec<(String, String)> = gated_verdicts
            .iter()
            .filter(|(_, v)| v != "PASS")
            .cloned()
            .collect();
        // A declared key that names no gated check at all would otherwise sit in
        // the file forever doing nothing, so it is an error in its own right.
        let unknown: Vec<String> = expected
            .iter()
            .filter(|(k, _)| !gated_verdicts.iter().any(|(gk, _)| gk == k))
            .map(|(k, _)| k.clone())
            .collect();
        let appeared: Vec<String> = reproduced
            .iter()
            .filter(|(k, _)| !expected.iter().any(|(ek, _)| ek == k))
            .map(|(k, v)| format!("{k} ({v})"))
            .collect();
        let disappeared: Vec<String> = expected
            .iter()
            .filter(|(k, _)| !reproduced.iter().any(|(rk, _)| rk == k))
            .filter(|(k, _)| !unknown.contains(k))
            .map(|(k, v)| {
                let now = gated_verdicts
                    .iter()
                    .find(|(gk, _)| gk == k)
                    .map(|(_, v)| v.as_str())
                    .unwrap_or("absent");
                format!("{k} (declared {v}, now {now})")
            })
            .collect();
        let changed: Vec<String> = expected
            .iter()
            .filter_map(|(k, ev)| {
                reproduced
                    .iter()
                    .find(|(rk, _)| rk == k)
                    .filter(|(_, rv)| rv != ev)
                    .map(|(_, rv)| format!("{k} (declared {ev}, reproduced {rv})"))
            })
            .collect();
        let contract_ok =
            unknown.is_empty() && appeared.is_empty() && disappeared.is_empty() && changed.is_empty();

        println!();
        println!("declared-failing-set contract ({EXPECTED_FAILURES_FILE})");
        println!("  {} gated check(s); {} declared failing, {} reproduced failing",
                 gated_verdicts.len(), expected.len(), reproduced.len());
        for (k, v) in gated_verdicts.iter() {
            let decl = expected.iter().find(|(ek, _)| ek == k).map(|(_, ev)| ev.as_str());
            let note = match (decl, v.as_str()) {
                (Some(ev), rv) if ev == rv => "declared, reproduced",
                (Some(_), "PASS") => "DECLARED FAILING BUT NOW PASSES — re-declare it",
                (Some(_), _) => "VERDICT CHANGED — re-declare it",
                (None, "PASS") => "in band",
                (None, _) => "NOT DECLARED — a new failure",
            };
            println!("  {k:<28} {v:<9} {note}");
        }

        // ── Artifacts ───────────────────────────────────────────────────────
        std::fs::create_dir_all(format!("{OUT_DIR}/json")).expect("create out dir");
        let mut j = String::from("{\n  \"cases\": [\n");
        for (k, c) in cases.iter().enumerate() {
            let _ = writeln!(
                j,
                "    {{\"config\": \"{}\", \"scheme\": \"{}\", \"n\": {}, \"n_cells\": {}, \
                 \"h_min\": {:.17e}, \"h_max\": {:.17e}, \"level0\": {}, \"level1\": {}, \
                 \"coarse_fine_faces\": {}, \"steps\": {}, \"dt\": {:.17e}, \"l1\": {:.17e}, \
                 \"linf\": {:.17e}, \"linf_seam\": {:.17e}, \"far_field\": {:.17e}, \
                 \"l1_mid\": {:.17e}, \"linf_seam_mid\": {:.17e}, \"secs\": {:.4}}}{}",
                json_escape(c.config.name()),
                json_escape(c.scheme.name()),
                c.n,
                c.n_cells,
                c.h_min,
                c.h_max,
                c.levels.0,
                c.levels.1,
                c.n_coarse_fine_faces,
                c.steps,
                c.dt,
                c.l1,
                c.linf,
                c.linf_seam,
                c.far_field,
                c.l1_mid,
                c.linf_seam_mid,
                c.secs,
                if k + 1 == cases.len() { "" } else { "," }
            );
        }
        j.push_str("  ],\n  \"ladders\": [\n");
        for (k, (scheme, config, order, fine2, monotone, verdict)) in rows.iter().enumerate() {
            let band = band_for(*scheme);
            let _ = writeln!(
                j,
                "    {{\"scheme\": \"{}\", \"config\": \"{}\", \"fitted_order\": {:.17e}, \
                 \"finest_pair_order\": {:.17e}, \"monotone\": {}, \"gated\": {}, \
                 \"design_order\": {}, \"band_lo\": {}, \"band_hi\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(scheme.name()),
                json_escape(config.name()),
                order,
                fine2,
                monotone,
                is_gated(band),
                if is_gated(band) { format!("{}", band.design) } else { "null".into() },
                if is_gated(band) { format!("{}", band.lo) } else { "null".into() },
                if is_gated(band) { format!("{}", band.hi) } else { "null".into() },
                json_escape(verdict),
                if k + 1 == rows.len() { "" } else { "," }
            );
        }
        // The SAME ladder rows again, keyed by `<scheme>_<config>`, so a
        // consumer can address one ladder by name. examples/VALIDATION.md is
        // generated by tools/registry.py, which resolves a JSON *path*; against
        // the list above that path has to be a positional index, and a
        // positional index would silently point at a different ladder if the
        // loop order here ever changed. `band_center` and `band_tol` restate the
        // band already in `band_lo` / `band_hi`, in the centre + half-width form
        // the generator's `center` + `band` comparison takes -- computed from lo
        // and hi here, never typed anywhere else.
        j.push_str("  ],\n  \"ladders_by_key\": {\n");
        for (k, (scheme, config, order, fine2, monotone, verdict)) in rows.iter().enumerate() {
            let band = band_for(*scheme);
            let _ = writeln!(
                j,
                "    \"{}_{}\": {{\"scheme\": \"{}\", \"config\": \"{}\",                  \"fitted_order\": {:.17e}, \"finest_pair_order\": {:.17e},                  \"monotone\": {}, \"gated\": {}, \"design_order\": {},                  \"band_lo\": {}, \"band_hi\": {}, \"band_center\": {},                  \"band_tol\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(scheme.name()),
                json_escape(config.name()),
                json_escape(scheme.name()),
                json_escape(config.name()),
                order,
                fine2,
                monotone,
                is_gated(band),
                if is_gated(band) { format!("{}", band.design) } else { "null".into() },
                if is_gated(band) { format!("{}", band.lo) } else { "null".into() },
                if is_gated(band) { format!("{}", band.hi) } else { "null".into() },
                if is_gated(band) {
                    format!("{:.17e}", 0.5 * (band.lo + band.hi))
                } else {
                    "null".into()
                },
                if is_gated(band) {
                    format!("{:.17e}", 0.5 * (band.hi - band.lo))
                } else {
                    "null".into()
                },
                json_escape(verdict),
                if k + 1 == rows.len() { "" } else { "," }
            );
        }
        j.push_str("  },\n  \"seam_local_orders\": [\n");
        for (k, (scheme, config, order)) in seam_rows.iter().enumerate() {
            let _ = writeln!(
                j,
                "    {{\"scheme\": \"{}\", \"config\": \"{}\", \"linf_seam_mid_order\": {:.17e}, \
                 \"gated\": false}}{}",
                json_escape(scheme.name()),
                json_escape(config.name()),
                order,
                if k + 1 == seam_rows.len() { "" } else { "," }
            );
        }
        j.push_str("  ],\n  \"first_order_diagnostic\": [\n");
        for (k, (config, ns, errs, order)) in fo_rows.iter().enumerate() {
            let _ = writeln!(
                j,
                "    {{\"config\": \"{}\", \"n\": {:?}, \"l1\": [{}], \
                 \"fitted_order_all_rungs\": {:.17e}, \"gated\": false}}{}",
                json_escape(config.name()),
                ns,
                errs.iter().map(|e| format!("{e:.17e}")).collect::<Vec<_>>().join(", "),
                order,
                if k + 1 == fo_rows.len() { "" } else { "," }
            );
        }
        let _ = writeln!(
            j,
            "  ],\n  \"withheld\": [{}],\n  \"gated_ladders\": {},\n  \"any_fail\": {},",
            withheld
                .iter()
                .map(|w| format!("\"{}\"", json_escape(w)))
                .collect::<Vec<_>>()
                .join(", "),
            n_gated,
            any_fail
        );
        // The contract's own verdict, written as EVIDENCE rather than retyped:
        // `examples/bench_amr_interface_order/bench.toml` reads
        // `declared_fail_contract.reproduced_exactly` out of this file, so the
        // generated examples/VALIDATION.md row goes red by itself the moment a
        // key appears, disappears or changes verdict.
        let str_list = |v: &[String]| {
            v.iter().map(|x| format!("\"{}\"", json_escape(x))).collect::<Vec<_>>().join(", ")
        };
        let pair_obj = |v: &[(String, String)]| {
            v.iter()
                .map(|(k, x)| format!("\"{}\": \"{}\"", json_escape(k), json_escape(x)))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let _ = writeln!(
            j,
            "  \"declared_fail_contract\": {{\n    \"file\": \"{}\",\n    \
             \"gated_verdicts\": {{{}}},\n    \"expected_failing\": {{{}}},\n    \
             \"reproduced_failing\": {{{}}},\n    \"appeared\": [{}],\n    \
             \"disappeared\": [{}],\n    \"changed_verdict\": [{}],\n    \
             \"unknown_declared_keys\": [{}],\n    \"reproduced_exactly\": {},\n    \
             \"result\": \"{}\"\n  }}\n}}",
            json_escape(EXPECTED_FAILURES_FILE),
            pair_obj(&gated_verdicts),
            pair_obj(&expected),
            pair_obj(&reproduced),
            str_list(&appeared),
            str_list(&disappeared),
            str_list(&changed),
            str_list(&unknown),
            contract_ok,
            json_escape(if contract_ok {
                "DECLARED FAIL, reproduced (not passed)"
            } else {
                "DECLARED FAIL, NOT reproduced"
            })
        );
        let jpath = format!("{OUT_DIR}/json/results.json");
        std::fs::write(&jpath, j).expect("write results.json");
        println!("\nwrote {jpath}");

        // Per-cell profiles of the finest rung, so the plot can show *where* the
        // error sits rather than only its norm.
        for c in cases.iter().filter(|c| !c.profile.is_empty()) {
            let mut s = String::from("x,hx,rho_num,rho_exact_avg,err,level\n");
            for &(x, hx, rn, re, lv) in &c.profile {
                let _ = writeln!(s, "{x:.17e},{hx:.17e},{rn:.17e},{re:.17e},{:.17e},{lv}", rn - re);
            }
            let p = format!("{OUT_DIR}/json/profile_{}_{}.csv", c.scheme.name(), c.config.name());
            std::fs::write(&p, s).expect("write profile");
        }

        // ── Summary ─────────────────────────────────────────────────────────
        println!();
        if !withheld.is_empty() {
            println!("WITHHELD ({} cases, wall-clock cap {max_secs}s): {}", withheld.len(), withheld.join(", "));
        }
        println!(
            "{} gated ladder(s); overall BAND verdict: {} (this is the band verdict, not the \
             exit status — see the declared-failing-set contract below)",
            n_gated,
            if any_fail { "FAIL" } else { "PASS" }
        );
        println!("total wall clock {:.1}s", t0.elapsed().as_secs_f64());

        // ── The exit status ─────────────────────────────────────────────────
        //
        // NOT "non-zero if any gated ladder failed". That rule is why this
        // benchmark sat outside `validation/run.sh`: its recorded result IS a
        // FAIL, so under a `set -e` suite it would have wedged the whole set red
        // forever over its own deliverable, and the only gate proving MUSCL keeps
        // 2nd order across a 2:1 seam was therefore the one gate CI never ran.
        //
        // The status is the CONTRACT's instead: 0 when the reproduced failing set
        // matches the committed declaration key for key, non-zero when it does
        // not. That catches a silent repair and a silent regression alike, which
        // "exit non-zero on any FAIL" cannot do once the FAIL is expected.
        //
        // Read the word, not the status: 0 here is "reproduced", NOT "passed".
        println!();
        if contract_ok {
            if expected.is_empty() {
                println!(
                    "declared-failing-set contract HELD: nothing is declared failing and \
                     nothing failed — PASS, all {n_gated} gated check(s) in band"
                );
            } else {
                println!(
                    "declared-failing-set contract HELD: DECLARED FAIL, reproduced (not passed) \
                     — {} of {n_gated} gated check(s) outside their pre-declared band, exactly \
                     the {} declared in {EXPECTED_FAILURES_FILE}",
                    reproduced.len(),
                    expected.len()
                );
                println!(
                    "  exit 0 means REPRODUCED, not PASSED. The claim under test (muscl_mc \
                     across the 2:1 seam) passes; the `first_order` control is the recorded \
                     FAIL and is not re-baselined."
                );
            }
            return;
        }
        println!("declared-failing-set contract BROKEN: DECLARED FAIL, NOT reproduced");
        for k in unknown.iter() {
            println!(
                "  UNKNOWN KEY {k}: declared in {EXPECTED_FAILURES_FILE} but it names no gated \
                 check in this run"
            );
        }
        for k in appeared.iter() {
            println!("  APPEARED {k}: a gated check left its band and is NOT declared — a regression");
        }
        for k in disappeared.iter() {
            println!(
                "  DISAPPEARED {k}: a declared failure no longer reproduces. If that is a real \
                 repair, say so in {EXPECTED_FAILURES_FILE}, README §5 and the manifest's \
                 `measured` line in the same commit; never absorb it silently"
            );
        }
        for k in changed.iter() {
            println!("  CHANGED {k}: same check, different verdict word");
        }
        eprintln!(
            "bench_amr_interface_order: the reproduced failing set does not match \
             {EXPECTED_FAILURES_FILE}. A number that moved is the finding — diagnose it, do not \
             edit the declaration to match."
        );
        std::process::exit(1);
    }
}
