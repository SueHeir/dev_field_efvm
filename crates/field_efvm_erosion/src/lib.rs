//! How fast does the plume dig?
//!
//! `field_efvm_erosion` is the CFD tier's **excess-shear erosion post-processor**: it
//! turns a wall-shear field measured by [`field_efvm_surface`] into an eroded mass flux,
//! a surface regression rate, and an accumulated crater depth and volume.
//!
//! It is the second half of the CFD→DIRT bridge. The first half is "what is the
//! gas doing to the wall" (`field_efvm_surface`); this is "what does the wall do about
//! it", in the one form the plume–surface-interaction literature has actually
//! calibrated against flight data.
//!
//! # Provenance, in one place
//!
//! * **Roberts (1964)**, *Exhaust jet–dust layer interaction during a lunar
//!   landing*, Proc. XIIIth IAC (Varna 1962) — the excess-shear-stress erosion
//!   theory. (Often cited as Roberts 1963, IAS Paper 63-50; the NTRS-indexed
//!   version is the 1964 IAC paper.)
//! * **Metzger, Lane & Immer (2008)**, *Modification of Roberts' theory for
//!   rocket exhaust plumes eroding lunar soil*, Earth & Space 2008 (ASCE),
//!   NTRS 20130012034 — the shear balance as implemented here, their Eq. (1).
//! * **Shurtz, Krolick, Weaver, Liever & West (2023)**, *Progress in plume
//!   induced erosion and cratering simulations with Loci/CHEM-DIGGEM*,
//!   NTRS 20230015629 — MSFC DIGGEM's power-law form (Eq. 1), its surface
//!   displacement (Eq. 2), and the time-compression device.
//!
//! Neither NASA source publishes numeric values for the calibration constants
//! (`α`, `C`, `n`, `τ_threshold`), so this crate ships **no defaults for them**.
//! Every one is a required caller input. See [`ErosionLaw`] for exactly what is
//! and is not implemented, and why.
//!
//! # Shape of the thing
//!
//! * [`ErosionLaw`] — the scalar law, `(τ, u) → ṁ`. Pure, allocation-free,
//!   one-sided at the threshold, unit-tested against its source equation.
//! * [`erode`] / [`ErosionField`] — the law evaluated over a station list, with
//!   the surface integrals (`Σ ṁ A`, eroded footprint, peaks).
//! * [`CraterDepth`] — time accumulation of the recession, `d = −[ṁ/ρ] dt`.
//! * [`ErosionPlugin`] — the GRASS plugin that does all of it each `Output`
//!   phase from the probe's `SurfaceLoads`.
//!
//! # Honest limitations
//!
//! * **Viscous-shear erosion only.** DIGGEM's own framing: "the model assumes
//!   that the erosion regime is limited to viscous shear erosion". Diffusion-
//!   driven flow, bearing-capacity failure and explosive cratering are other
//!   regimes and are not modelled.
//! * **One-way coupled.** Nothing here moves the mesh or feeds back on the flow,
//!   so it inherits DIGGEM's original limitation to shallow craters. A two-way
//!   version needs a deforming wall, which is a DEM-coupler concern
//!   (`dev_couple_dem_cfd`), not this crate's.
//! * **No particle-size distribution, no ejecta.** Metzger 2008's integration
//!   over `P(D)`, its ejection-angle model and the Sheldon–Kanhere divot model
//!   are all downstream of `ṁ` and are not implemented.

mod field;
mod law;
mod plugin;

pub use field::{erode, erode_with, CraterDepth, ErosionField, Regolith};
pub use law::ErosionLaw;
pub use plugin::{erosion_system, ErosionPlugin};
