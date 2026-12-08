//! Where is the wave, and did it converge?
//!
//! `field_efvm_diag` is the CFD tier's **benchmark diagnostics** crate. Two kinds of
//! thing live here, and both are measuring instruments shipped with their own
//! noise floor — which is what they have in common and why they share a crate:
//!
//! * **Locators.** Given a field sampled on cell centres, report the position
//!   of a discontinuity to sub-cell precision, with an honest account of the
//!   locator's own noise. These exist because four benchmarks had each written
//!   the same thing by hand, with four different answers to the same questions
//!   (what counts as a front? where exactly is it? when is there no front at
//!   all?), and because the benchmarks that come next — oblique shock,
//!   Prandtl–Meyer, double Mach reflection, under-expanded jet Mach disk — have
//!   no way to say where a wave is at all.
//! * **The convergence reduction** ([`convergence`]). Given a refinement
//!   ladder, restrict the reference onto each level, reduce to one error per
//!   level, fit the order — and screen the ladder for the difference between
//!   round-off saturation and a real loss of convergence. This existed nine
//!   times over, and its per-rung screen existed exactly once.
//!
//! * **Wall heat-flux and shear-stress diagnostics** ([`wall_flux`]). Given a
//!   structured mesh and conserved state, extract boundary heat flux and wall
//!   shear stress through `field_efvm_solver`'s own `viscous_cell_states_pr` and
//!   `viscous_face_flux` — never a post-hoc finite difference — with explicit
//!   coordinate-frame and wall-normal sign conventions, SoA boundary profiles,
//!   and wall-normal flux columns.
//!
//! See `README.md` for the provenance of every rule here.
//!
//! # The four things in here
//!
//! * [`detect_features`] — a resolution-independent **1-D** locator. It finds
//!   *all* the discontinuities on a line (shocks and contacts alike), using a
//!   scale-`w` jump with both an absolute and a relative threshold, and places
//!   each one where the field crosses the midpoint between its median left and
//!   median right states. Harvested from `bench_blast_waves`.
//!
//! * [`locate_front`] / [`scan_front`] — a **2-D row-wise front** locator: one
//!   front position per transverse row, giving `x_s(y)`. The detection rule is
//!   selectable ([`FrontRule`]) because the two benchmarks that needed this
//!   wanted genuinely different things, and both are right for their case:
//!   [`FrontRule::GradientMax`] (density-gradient maximum with parabolic
//!   sub-cell refinement, from `bench_billig_standoff`) and
//!   [`FrontRule::HalfJumpCrossing`] (first crossing of the half-jump level,
//!   from `bench_carbuncle`).
//!
//! * [`restrict`] / [`l1_error`] / [`frac_error`] / [`fitted_order`] /
//!   [`log_log_slope`] / [`screen_rungs`] — the **convergence reduction** every
//!   refinement ladder in the repository was writing by hand: exact
//!   conservative block restriction of a reference onto a coarse level, the two
//!   error norms in use, the log-log fit, and the per-rung screen that tells
//!   round-off saturation (discard) apart from a genuine convergence stall
//!   (FAIL). See [`convergence`]. This is the one part of the crate that is not
//!   about *where* a wave is; it is here because it is the same kind of thing —
//!   a measuring instrument with a stated noise floor — and because the
//!   benchmarks that call the locators are the benchmarks that fit the ladders.
//!
//! * [`measure_subcell_noise`] / [`measure_front_noise`] — the locator's own
//!   **noise floor**, measured rather than assumed. A sub-cell locator is a
//!   measuring instrument and an instrument without an error bar cannot support
//!   a tolerance. `bench_billig_standoff` gates front roughness at `0.5` cells
//!   and measured `0.465` on one case: a 7 % margin on a diagnostic that is
//!   supposed to sit an order of magnitude above locator noise. Whether that
//!   0.465 is a carbuncle or an artefact of the locator is not a matter of
//!   opinion — it is [`measure_front_noise`].
//!
//! # Conventions
//!
//! * Positions are in the same units as the `xs` passed in; *errors*,
//!   *roughness*, *asymmetry* and *protrusion* are always reported in **cells**
//!   (divided by `dx`), because that is the only scale on which a band is
//!   resolution-independent.
//! * A locator that cannot find a front returns `None`. It never returns a
//!   position it does not believe in. Callers that treat "no front" as a
//!   failure must say so themselves — see `bench_carbuncle`, where an absent
//!   nose front is an automatic FAIL rather than a vacuous pass.
//! * Everything is allocation-free on the hot path except the `Vec` returns,
//!   and nothing here is `Plugin`: these are diagnostics a benchmark calls on a
//!   converged state, not scheduled systems.

pub mod convergence;
mod features;
mod front;
mod noise;
mod parabola;

pub mod mesh;
pub mod vortex;
pub mod wall_flux;

pub use convergence::{
    fitted_order, frac_error, l1_error, log_log_slope, restrict, restrict_checked, screen_rungs,
    RestrictError, RungScan, RungScreen, Verdict,
};
pub use features::{detect_features, median, Feature, ScaleJumpRule};
pub use front::{locate_front, scan_front, Front, FrontHit, FrontRule, Row, SearchWindow};
pub use noise::{
    budget_from_position_noise, measure_front_noise, measure_subcell_noise,
    tolerance_above_noise, FrontNoiseBudget, FrontProbeGeometry, ProbeProfile, ProbeShape,
    SubcellNoise,
};
pub use parabola::{fit_even_parabola, nose_protrusion, EvenParabola, Protrusion};
pub use vortex::{vortex_state, ShuVortex};
pub use wall_flux::{
    extract_boundary_wall_flux, extract_wall_normal_column, BoundaryWallFlux, WallFaceSample,
    WallFluxCache, WallNormalColumn,
};
