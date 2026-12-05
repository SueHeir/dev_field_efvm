//! Where is the wave?
//!
//! `cfd_diag` is the CFD tier's shock/contact **locator** crate: given a field
//! sampled on cell centres it reports the position of a discontinuity, to
//! sub-cell precision, together with an honest account of its own noise.
//!
//! It exists because four benchmarks had each written the same thing by hand,
//! with four different answers to the same questions (what counts as a front?
//! where exactly is it? when is there no front at all?), and because the
//! benchmarks that come next — oblique shock, Prandtl–Meyer, double Mach
//! reflection, under-expanded jet Mach disk — have no way to say where a wave
//! is at all. See `README.md` for the provenance of every rule here.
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
//! * [`fit_waves`] — a **fixed-wavenumber multi-mode least-squares fit**: given
//!   wavenumbers the physics already fixes, report each family's amplitude and
//!   phase. The wavenumbers are inputs, never parameters, which is what stops
//!   the fit from sliding onto whatever ripple the scheme produced and
//!   reporting a healthy amplitude for a wave that is not there. Harvested from
//!   `bench_shu_osher`; `bench_carbuncle`'s odd-even duct needs the same thing.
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

mod features;
mod front;
mod noise;
mod parabola;
mod wavefit;

pub mod mesh;

pub use features::{detect_features, median, Feature, ScaleJumpRule};
pub use front::{locate_front, scan_front, Front, FrontHit, FrontRule, Row, SearchWindow};
pub use noise::{
    budget_from_position_noise, measure_front_noise, measure_subcell_noise,
    tolerance_above_noise, FrontNoiseBudget, FrontProbeGeometry, ProbeProfile, ProbeShape,
    SubcellNoise,
};
pub use parabola::{fit_even_parabola, nose_protrusion, EvenParabola, Protrusion};
pub use wavefit::{fit_waves, wrap_pi, Trend, WaveFit, WaveFitError, WaveMode};
