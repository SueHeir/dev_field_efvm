//! Snapshot recorder: the run writes a *movie*, not a wall of VTK files.
//!
//! Every bench in this repo ends with static PNGs. A shock that is *moving* is
//! the thing a picture cannot show, and a per-step VTK dump is not a usable
//! substitute: `bench_carbuncle`'s Mach 20 cylinder at 40 cells/D runs 12 000
//! steps, and ASCII VTK of its 50 × 81 interior would be ~1.4 GB of text for a
//! frame every ten steps. So this module writes one **append-only binary
//! stream** per run — `.cfdmovie` — holding only the scalars a frame actually
//! needs, as `f32`:
//!
//! | scalars | bytes/frame at 50 × 81 | 1200 frames |
//! |---|---|---|
//! | 4 (`rho`, `p`, `M`, schlieren) | 64.8 kB | 78 MB |
//!
//! Measured stream sizes for committed renders: `cyl_m20_n40_hllc.cfdmovie`
//! (50×81, 5 fields, 241 frames) = 19,526,159 B; `wc_hllc1_N400.cfdmovie`
//! (400×1, 4 fields, 191 frames) = 1,226,626 B. `f32` is a deliberate loss for
//! visualization; the run's validated `f64` output is untouched. The renderer
//! (`examples/_sweeplib/render_movie.py`) turns `.cfdmovie` into MP4 + GIF.
//!
//! # What it must not do
//!
//! Perturb the run. The recorder is **read-only** with respect to `CfdState`:
//! it never writes a field, never touches `SolverConfig`, and takes its
//! `dt`/step from `SolverState` rather than imposing one. The gate for that
//! claim is in this file ([`tests::recording_does_not_move_the_solution`]) and
//! in each bench's own driver, which runs the case with and without `--movie`
//! and compares the committed final-state output byte for byte.
//!
//! # The format, version 1
//!
//! Little-endian throughout. The header is written lazily, on the first frame,
//! because the mesh dimensions and the solid mask are only known once the app
//! has been prepared.
//!
//! ```text
//! magic     8 bytes   "CFDMOVIE"
//! version   u32       1
//! flags     u32       0 (reserved)
//! dims      3 × u32   ni, nj, nk           interior cells, this rank
//! bounds_lo 3 × f64   outer face coordinate, low side
//! bounds_hi 3 × f64   outer face coordinate, high side
//! n_fields  u32
//!   per field:  u32 name_len, name_len bytes of UTF-8
//! meta_len  u32
//! meta      meta_len bytes of UTF-8, "key = value\n" lines
//! ```
//!
//! then zero or more fixed-size frames:
//!
//! ```text
//! sentinel  u32       0x4D415246  ("FRAM" little-endian)
//! step      u64
//! time      f64
//! values    n_fields × ni·nj·nk × f32, i-fastest (k-outer), field-major
//! ```
//!
//! Fixed-size frames are deliberate: a reader gets the frame count from the
//! file length without an index, and a run killed by a wall clock leaves a file
//! whose complete frames are all still readable. The sentinel is what makes a
//! truncated final frame detectable rather than silently decoded as data.
//! `MovieFile::parse` drops a trailing partial frame silently and errors on a
//! bad sentinel.
//!
//! **Scope limit (v1):** because frames are fixed-size, AMR regrid and
//! rank-count changes mid-stream are out of scope for version 1 (the recorder
//! refuses to write a frame whose `dims` differ from the header).
//!
//! # Fields and Provenance
//!
//! * `density`, `pressure`, `temperature`, `mach`, `speed`: primitives via the
//!   run's `Eos`.
//! * `schlieren`: **raw** `|∇ρ|` (central differences reaching into ghosts),
//!   stored unshaded so the renderer normalises `S = exp(-k |∇ρ| / |∇ρ|_max)`
//!   over the whole movie with a fixed colour scale.
//! * `solid`: `1.0` in an immersed-body cell, `0.0` in fluid (per frame, for
//!   moving bodies). Immersed-body cells record `NaN` for all other fields so
//!   mirrored ghost states never skew colour scales.
//! * `meta`: carries plate title, `host` (`MAC_RUN_HOST` on Mac minis, else
//!   local hostname), `arch`, and `created_unix`.
//!
//! # Two-layer non-perturbation gate
//!
//! 1. Unit test `recording_does_not_move_the_solution` in this module compares
//!    final `CfdState` as raw bit patterns with vs without `MovieWriterPlugin`.
//! 2. `examples/_sweeplib/movie_gate.py` runs real bench cases twice (recorded
//!    vs unrecorded) and diffs every output file byte-for-byte (skipping only
//!    wall-clock/host lines). Both layers passed on `Elizabeths-Mac-Mini`
//!    (`aarch64-apple-darwin`) on 2026-12-05.
//!
//! # Cadence
//!
//! [`MovieCadence::EverySteps`] for "N steps", [`MovieCadence::EveryDt`] for
//! "every Δt of simulation time" — the one you want when the run's `dt` is
//! CFL-driven and changes under you, because it gives a movie whose playback
//! rate is proportional to physical time. Either way a step is recorded at most
//! once, so an explicit [`capture_movie_frame`] for the final state cannot
//! double-write a frame the scheduled system already took.

use std::cell::RefCell;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Seek, Write};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use field_efvm_eos::{Eos, EosResource};
use field_efvm_solver::{RkStage, SolverState};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
use grass_scheduler::Res;

/// File magic, 8 bytes.
pub const MAGIC: &[u8; 8] = b"CFDMOVIE";
/// Format version this module writes and reads.
pub const VERSION: u32 = 1;
/// Per-frame sentinel, `"FRAM"` little-endian.
pub const FRAME_SENTINEL: u32 = 0x4D41_5246;

// ─── Fields ─────────────────────────────────────────────────────────────────

/// One scalar per cell, per frame.
///
/// `Schlieren` is the *numerical schlieren* magnitude `|∇ρ|`, stored **raw**
/// (not shaded): the usual `exp(-k|∇ρ|/|∇ρ|ₘₐₓ)` mapping needs a maximum over
/// the whole movie, which only the renderer — who has seen every frame — can
/// take. Storing the shaded value here would bake in a per-frame normalisation
/// and make the colour scale move, which is exactly what a movie must not do.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MovieField {
    Density,
    Pressure,
    Temperature,
    Mach,
    /// `|∇ρ|`, central differences into the ghost band.
    Schlieren,
    /// `|u|`.
    Speed,
    /// `1.0` in an immersed-body cell, `0.0` in fluid. Written per frame rather
    /// than once in the header so that a *moving* body records correctly.
    Solid,
}

impl MovieField {
    /// The name written into the header and used by the renderer.
    pub fn name(self) -> &'static str {
        match self {
            MovieField::Density => "density",
            MovieField::Pressure => "pressure",
            MovieField::Temperature => "temperature",
            MovieField::Mach => "mach",
            MovieField::Schlieren => "schlieren",
            MovieField::Speed => "speed",
            MovieField::Solid => "solid",
        }
    }

    /// Parse a `--movie-fields` token. Accepts the header names above, plus
    /// `rho`, `p`, `t`, `m`, `grad_rho` and `vel` as aliases.
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "density" | "rho" => Some(MovieField::Density),
            "pressure" | "p" => Some(MovieField::Pressure),
            "temperature" | "t" => Some(MovieField::Temperature),
            "mach" | "m" => Some(MovieField::Mach),
            "schlieren" | "grad_rho" => Some(MovieField::Schlieren),
            "speed" | "vel" => Some(MovieField::Speed),
            "solid" => Some(MovieField::Solid),
            _ => None,
        }
    }

    /// The default set: what a compressible run wants to look at.
    pub fn default_set() -> Vec<Self> {
        vec![
            MovieField::Density,
            MovieField::Pressure,
            MovieField::Mach,
            MovieField::Schlieren,
        ]
    }
}

/// `|∇ρ|` at interior cell `(i, j, k)` by central differences, reaching into
/// the ghost band at the subdomain edge (so the edge value is a real centred
/// difference, not a one-sided one of different order).
///
/// Degenerate axes are skipped: a 1-D tube (`nj = nk = 1`) contributes only the
/// `x` term, which is right — the transverse "gradient" of a y-uniform state is
/// zero by construction and differencing one cell against its own mirror image
/// would only add noise. With no ghost layers at all the difference falls back
/// to one-sided.
pub fn grad_rho_mag<M: StructuredMesh>(mesh: &M, state: &CfdState, i: usize, j: usize, k: usize) -> f64 {
    let dims = mesh.dims();
    let ng = mesh.n_ghost();
    let raw = [i + ng, j + ng, k + ng];
    let mut sum = 0.0;
    for axis in 0..3 {
        if dims[axis] < 2 {
            continue; // degenerate axis: no gradient to take
        }
        let n = raw[axis];
        let idx_at = |m: usize| {
            let mut r = raw;
            r[axis] = m;
            mesh.idx_raw(r[0], r[1], r[2])
        };
        let h = mesh.spacing(axis, [i, j, k][axis]);
        let d = if ng >= 1 {
            (state.u[idx_at(n + 1)].rho - state.u[idx_at(n - 1)].rho) / (2.0 * h)
        } else if [i, j, k][axis] == 0 {
            (state.u[idx_at(n + 1)].rho - state.u[idx_at(n)].rho) / h
        } else if [i, j, k][axis] + 1 == dims[axis] {
            (state.u[idx_at(n)].rho - state.u[idx_at(n - 1)].rho) / h
        } else {
            (state.u[idx_at(n + 1)].rho - state.u[idx_at(n - 1)].rho) / (2.0 * h)
        };
        sum += d * d;
    }
    sum.sqrt()
}

/// Sample one scalar at one cell. `solid` is the immersed-body mask if the run
/// has one.
fn sample<M: StructuredMesh>(
    field: MovieField,
    mesh: &M,
    state: &CfdState,
    eos: &dyn Eos,
    solid: Option<&SolidMask>,
    ijk: [usize; 3],
) -> f64 {
    let [i, j, k] = ijk;
    let c = mesh.idx(i, j, k);
    let u: &ConsVar = &state.u[c];
    let blocked = solid.map(|m| m.solid[c]).unwrap_or(false);
    match field {
        MovieField::Solid => {
            return if blocked { 1.0 } else { 0.0 };
        }
        // An immersed-body cell carries whatever the IBM last mirrored into it.
        // That is the right thing for the flux stencil and the wrong thing for
        // a colour scale: a staircase body's interior states are off the fluid
        // range and would set the scale for every frame. Report a NaN, which
        // the renderer masks, instead of a number that is not a measurement.
        _ if blocked => return f64::NAN,
        MovieField::Schlieren => return grad_rho_mag(mesh, state, i, j, k),
        _ => {}
    }
    match field {
        MovieField::Density => u.rho,
        MovieField::Pressure => eos.pressure(u),
        MovieField::Temperature => eos.cons_to_prim(u).t,
        MovieField::Mach => {
            let v = u.velocity();
            let vmag = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let a = eos.sound_speed(u);
            if a > 0.0 && a.is_finite() {
                vmag / a
            } else {
                f64::NAN
            }
        }
        MovieField::Speed => {
            let v = u.velocity();
            (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
        }
        MovieField::Schlieren | MovieField::Solid => unreachable!("handled above"),
    }
}

// ─── Cadence ────────────────────────────────────────────────────────────────

/// When to take a frame.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum MovieCadence {
    /// Every `n` completed steps. `n = 0` records nothing automatically; only
    /// explicit [`capture_movie_frame`] calls write.
    EverySteps(u64),
    /// Every `dt` of **simulation** time. The frame is taken on the first
    /// completed step at or past each multiple of `dt`, so a CFL-driven run
    /// whose `dt` shrinks still yields a movie that plays at a constant
    /// physical rate.
    EveryDt(f64),
}

// ─── Recorder ───────────────────────────────────────────────────────────────

/// What the header carries besides geometry: a title for the renderer to put on
/// the plate, and provenance (host, arch, wall-clock start) so a committed
/// movie says where it was computed.
#[derive(Clone, Debug, Default)]
pub struct MovieMeta {
    pub title: String,
    pub extra: Vec<(String, String)>,
}

impl MovieMeta {
    /// Title plus the host this process is running on.
    ///
    /// `MAC_RUN_HOST` is recorded when present (that is the Mac mini's own
    /// name, which is the host that did the arithmetic) and `host` otherwise
    /// falls back to `HOSTNAME`/`hostname`. The architecture triple comes from
    /// `std::env::consts`, so an aarch64-apple-darwin movie is never mistaken
    /// for an x86_64-linux one — the fleet's rule for any number off a Mac.
    pub fn new(title: impl Into<String>) -> Self {
        let host = std::env::var("MAC_RUN_HOST")
            .or_else(|_| std::env::var("HOSTNAME"))
            .ok()
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| {
                std::process::Command::new("hostname")
                    .output()
                    .ok()
                    .and_then(|o| String::from_utf8(o.stdout).ok())
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .unwrap_or_else(|| "unknown-host".to_string())
            });
        let arch = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
        let created = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs().to_string())
            .unwrap_or_else(|_| "0".to_string());
        Self {
            title: title.into(),
            extra: vec![
                ("host".to_string(), host),
                ("arch".to_string(), arch),
                ("created_unix".to_string(), created),
            ],
        }
    }

    pub fn with(mut self, key: impl Into<String>, value: impl Into<String>) -> Self {
        self.extra.push((key.into(), value.into()));
        self
    }

    fn encode(&self) -> String {
        let mut s = String::new();
        let clean = |v: &str| v.replace(['\n', '\r'], " ");
        let _ = writeln!(s, "title = {}", clean(&self.title));
        for (k, v) in &self.extra {
            let _ = writeln!(s, "{} = {}", clean(k), clean(v));
        }
        s
    }
}

/// How a run's movie is configured.
#[derive(Clone, Debug)]
pub struct MovieConfig {
    pub path: PathBuf,
    pub cadence: MovieCadence,
    pub fields: Vec<MovieField>,
    pub meta: MovieMeta,
}

impl MovieConfig {
    pub fn new(path: impl Into<PathBuf>) -> Self {
        Self {
            path: path.into(),
            cadence: MovieCadence::EverySteps(10),
            fields: MovieField::default_set(),
            meta: MovieMeta::new(""),
        }
    }
    pub fn every_steps(mut self, n: u64) -> Self {
        self.cadence = MovieCadence::EverySteps(n);
        self
    }
    pub fn every_dt(mut self, dt: f64) -> Self {
        assert!(dt > 0.0, "movie cadence dt must be positive, got {dt}");
        self.cadence = MovieCadence::EveryDt(dt);
        self
    }
    pub fn with_fields(mut self, fields: Vec<MovieField>) -> Self {
        assert!(!fields.is_empty(), "a movie needs at least one field");
        self.fields = fields;
        self
    }
    pub fn with_meta(mut self, meta: MovieMeta) -> Self {
        self.meta = meta;
        self
    }
}

/// The open `.cfdmovie` stream. A resource, so a scheduled system can own it;
/// also usable directly by a bench that drives `app.run()` itself.
pub struct MovieRecorder {
    cfg: MovieConfig,
    out: Option<BufWriter<File>>,
    header: Option<[usize; 3]>,
    frames: u64,
    last_step: Option<u64>,
    next_time: f64,
    /// First I/O error, kept so the run can report it without aborting. A movie
    /// is a diagnostic; losing it must not kill a validation case.
    error: Option<String>,
}

impl MovieRecorder {
    /// Create the file's parent directory and open it for writing. The header
    /// waits for the first frame.
    pub fn new(cfg: MovieConfig) -> Self {
        let mut error = None;
        let out = (|| -> std::io::Result<BufWriter<File>> {
            if let Some(dir) = cfg.path.parent() {
                if !dir.as_os_str().is_empty() {
                    std::fs::create_dir_all(dir)?;
                }
            }
            Ok(BufWriter::new(File::create(&cfg.path)?))
        })()
        .map_err(|e| error = Some(format!("cannot open {}: {e}", cfg.path.display())))
        .ok();
        let next_time = match cfg.cadence {
            MovieCadence::EveryDt(_) => 0.0,
            MovieCadence::EverySteps(_) => f64::INFINITY,
        };
        Self { cfg, out, header: None, frames: 0, last_step: None, next_time, error }
    }

    pub fn path(&self) -> &Path {
        &self.cfg.path
    }
    pub fn fields(&self) -> &[MovieField] {
        &self.cfg.fields
    }
    pub fn frames(&self) -> u64 {
        self.frames
    }
    /// The first I/O error, if the recorder has given up.
    pub fn error(&self) -> Option<&str> {
        self.error.as_deref()
    }

    /// Is `(step, time)` a frame, per the configured cadence? Pure predicate;
    /// does not consume the slot.
    pub fn due(&self, step: u64, time: f64) -> bool {
        if self.last_step == Some(step) {
            return false;
        }
        match self.cfg.cadence {
            MovieCadence::EverySteps(n) => n > 0 && step.is_multiple_of(n),
            MovieCadence::EveryDt(_) => time >= self.next_time,
        }
    }

    /// Write one frame, unconditionally (except that a step is never recorded
    /// twice). Returns `true` if bytes were written.
    pub fn write_frame<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        state: &CfdState,
        eos: &dyn Eos,
        solid: Option<&SolidMask>,
        step: u64,
        time: f64,
    ) -> bool {
        if self.error.is_some() || self.last_step == Some(step) {
            return false;
        }
        let dims = mesh.dims();
        if let Err(e) = self.write_frame_inner(mesh, state, eos, solid, step, time, dims) {
            self.error = Some(format!("{}: {e}", self.cfg.path.display()));
            self.out = None;
            return false;
        }
        self.last_step = Some(step);
        self.frames += 1;
        if let MovieCadence::EveryDt(dt) = self.cfg.cadence {
            // Advance past `time` on a whole number of dt, so a step that
            // overshoots several intervals does not then fire on every
            // subsequent step trying to catch up.
            let n = (time / dt).floor() + 1.0;
            self.next_time = self.next_time.max(n * dt);
        }
        true
    }

    #[allow(clippy::too_many_arguments)]
    fn write_frame_inner<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        state: &CfdState,
        eos: &dyn Eos,
        solid: Option<&SolidMask>,
        step: u64,
        time: f64,
        dims: [usize; 3],
    ) -> std::io::Result<()> {
        if self.header.is_none() {
            let hdr = self.encode_header(mesh, dims);
            let w = self.out.as_mut().expect("writer open when error is None");
            w.write_all(&hdr)?;
            self.header = Some(dims);
        }
        let locked = self.header.expect("header written");
        if locked != dims {
            // An AMR regrid or a rank change mid-run would silently corrupt a
            // fixed-frame-size stream. Refuse rather than write a frame the
            // reader cannot segment.
            return Err(std::io::Error::other(format!(
                "mesh dims changed from {locked:?} to {dims:?}; .cfdmovie v1 frames are fixed size"
            )));
        }
        let [ni, nj, nk] = dims;
        let mut buf: Vec<u8> = Vec::with_capacity(20 + 4 * ni * nj * nk * self.cfg.fields.len());
        buf.extend_from_slice(&FRAME_SENTINEL.to_le_bytes());
        buf.extend_from_slice(&step.to_le_bytes());
        buf.extend_from_slice(&time.to_le_bytes());
        for &f in &self.cfg.fields {
            for k in 0..nk {
                for j in 0..nj {
                    for i in 0..ni {
                        let v = sample(f, mesh, state, eos, solid, [i, j, k]) as f32;
                        buf.extend_from_slice(&v.to_le_bytes());
                    }
                }
            }
        }
        let w = self.out.as_mut().expect("writer open when error is None");
        w.write_all(&buf)
    }

    fn encode_header<M: StructuredMesh>(&self, mesh: &M, dims: [usize; 3]) -> Vec<u8> {
        let [ni, nj, nk] = dims;
        let mut h = Vec::with_capacity(128);
        h.extend_from_slice(MAGIC);
        h.extend_from_slice(&VERSION.to_le_bytes());
        h.extend_from_slice(&0u32.to_le_bytes()); // flags
        for n in [ni, nj, nk] {
            h.extend_from_slice(&(n as u32).to_le_bytes());
        }
        // Outer face coordinates of the interior block, per axis: the extent a
        // renderer must use for `imshow`'s extent so the picture is to scale.
        let n = [ni, nj, nk];
        let mut lo = [0.0f64; 3];
        let mut hi = [0.0f64; 3];
        let origin = mesh.cell_centroid(mesh.idx(0, 0, 0));
        for axis in 0..3 {
            let mut c = [0usize; 3];
            c[axis] = n[axis] - 1;
            let far = mesh.cell_centroid(mesh.idx(c[0], c[1], c[2]));
            lo[axis] = origin[axis] - 0.5 * mesh.spacing(axis, 0);
            hi[axis] = far[axis] + 0.5 * mesh.spacing(axis, n[axis] - 1);
        }
        for v in lo.iter().chain(hi.iter()) {
            h.extend_from_slice(&v.to_le_bytes());
        }
        h.extend_from_slice(&(self.cfg.fields.len() as u32).to_le_bytes());
        for f in &self.cfg.fields {
            let b = f.name().as_bytes();
            h.extend_from_slice(&(b.len() as u32).to_le_bytes());
            h.extend_from_slice(b);
        }
        let meta = self.cfg.meta.encode();
        h.extend_from_slice(&(meta.len() as u32).to_le_bytes());
        h.extend_from_slice(meta.as_bytes());
        h
    }

    /// Flush the stream. Called on app cleanup; safe to call more than once.
    pub fn finish(&mut self) {
        if let Some(w) = self.out.as_mut() {
            if let Err(e) = w.flush() {
                self.error = Some(format!("{}: flush failed: {e}", self.cfg.path.display()));
            }
        }
        // Zero frames means zero bytes: an empty, header-less file. Leave it —
        // a 0-byte `.cfdmovie` is unambiguous, where a lone header would look
        // like a movie with no frames for a reason the reader cannot see.
        self.out = None;
    }

    /// Bytes on disk so far (post-flush), for the run's own log line.
    pub fn bytes_written(&mut self) -> u64 {
        if let Some(w) = self.out.as_mut() {
            let _ = w.flush();
            if let Ok(p) = w.get_mut().stream_position() {
                return p;
            }
        }
        std::fs::metadata(&self.cfg.path).map(|m| m.len()).unwrap_or(0)
    }
}

impl Drop for MovieRecorder {
    fn drop(&mut self) {
        self.finish();
    }
}

// ─── Plugin ─────────────────────────────────────────────────────────────────

/// Resource wrapper so a scheduled system *and* a hand-written run loop can
/// both reach the recorder.
///
/// The `RefCell` is not decoration. The pinned GRASS `App` (rev `becbc61`)
/// exposes `get_resource_ref` and no `get_resource_mut`, so a bench that drives
/// `app.run()` itself — which is every bench here — cannot borrow a resource
/// mutably from outside a system. Interior mutability is the way to write a
/// frame from the run loop without touching the substrate; adding
/// `get_resource_mut` to GRASS would be a substrate change, and this does not
/// need one. (`ResMut` inside a system would work; `Res` plus `borrow_mut` is
/// the same cell either way, and keeps one access path instead of two.)
pub struct MovieProbe(pub RefCell<MovieRecorder>);

/// `Output`: take a frame at the configured cadence, once per **completed**
/// step.
///
/// Gated on `rk_stage == First`, the solver's "a full step just finished" flag,
/// for the same reason the residual probe is: an RK3 run would otherwise record
/// three frames per step, two of them mid-stage states that are not solutions
/// of anything.
pub fn movie_capture_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    sstate: Res<SolverState>,
    eos: Res<EosResource>,
    probe: Res<MovieProbe>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    let mut rec = probe.0.borrow_mut();
    if !rec.due(sstate.step, sstate.time) {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask = reg.get::<SolidMask>();
    rec.write_frame(&*mesh, &state, &*eos.0, mask.as_deref(), sstate.step, sstate.time);
}

/// Take a frame **now**, outside the schedule.
///
/// For the initial condition (which no `Output` pass ever sees, because the
/// first one runs after the first step) and for the final state of a bench whose
/// step count is not a multiple of the cadence. A step already recorded is not
/// recorded twice, so calling this after the last `app.run()` is always safe.
/// Returns `true` if a frame was written.
pub fn capture_movie_frame<M: StructuredMesh>(app: &App) -> bool {
    let (Some(mesh), Some(reg), Some(sstate), Some(eos), Some(probe)) = (
        app.get_resource_ref::<M>(),
        app.get_resource_ref::<FieldRegistry>(),
        app.get_resource_ref::<SolverState>(),
        app.get_resource_ref::<EosResource>(),
        app.get_resource_ref::<MovieProbe>(),
    ) else {
        return false;
    };
    let Some(state) = reg.get::<CfdState>() else {
        return false;
    };
    let mask = reg.get::<SolidMask>();
    // Bound, not returned directly: as a tail expression the `borrow_mut()`
    // temporary would outlive `probe`.
    let wrote = probe.0.borrow_mut().write_frame(
        &*mesh,
        &state,
        &*eos.0,
        mask.as_deref(),
        sstate.step,
        sstate.time,
    );
    wrote
}

/// Flush the stream and print a one-line summary under `prefix`.
///
/// What a bench calls after its last `app.run()` (and after its final
/// [`capture_movie_frame`]) instead of reaching into the resource itself.
/// Returns `false` if the recorder hit an I/O error, which a bench may report
/// but should not treat as a case failure — a lost movie is a lost diagnostic,
/// not a wrong answer.
pub fn finish_movie(app: &App, prefix: &str) -> bool {
    let Some(probe) = app.get_resource_ref::<MovieProbe>() else {
        return true;
    };
    let mut rec = probe.0.borrow_mut();
    rec.finish();
    let (n, bytes, path) = (rec.frames(), rec.bytes_written(), rec.path().display().to_string());
    match rec.error() {
        Some(e) => {
            eprintln!("{prefix}movie ERROR: {e} ({n} frames written before it)");
            false
        }
        None => {
            println!("{prefix}movie: {n} frames, {bytes} bytes -> {path}");
            true
        }
    }
}

/// Records a `.cfdmovie` for the run. Opt-in: nothing pulls it in.
///
/// Read-only with respect to the solution — see this module's header, and the
/// `recording_does_not_move_the_solution` test.
pub struct MovieWriterPlugin<M: StructuredMesh> {
    cfg: MovieConfig,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> MovieWriterPlugin<M> {
    pub fn new(cfg: MovieConfig) -> Self {
        Self { cfg, _marker: PhantomData }
    }
}

impl<M: StructuredMesh> Plugin for MovieWriterPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(MovieProbe(RefCell::new(MovieRecorder::new(self.cfg.clone()))));
        app.add_update_system(movie_capture_system::<M>, MeshScheduleSet::Output);
        app.add_cleanup_with_app(move |app: &mut App| {
            finish_movie(app, "MovieWriterPlugin: ");
        });
    }
    fn provides(&self) -> Vec<&str> {
        vec!["movie"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh", "solver"]
    }
}

// ─── Reader (for tests and for Rust-side gates) ─────────────────────────────

/// A decoded `.cfdmovie`.
#[derive(Clone, Debug)]
pub struct MovieFile {
    pub dims: [usize; 3],
    pub bounds_lo: [f64; 3],
    pub bounds_hi: [f64; 3],
    pub field_names: Vec<String>,
    pub meta: Vec<(String, String)>,
    /// `(step, time, values)`, `values` laid out field-major then i-fastest.
    pub frames: Vec<(u64, f64, Vec<f32>)>,
}

impl MovieFile {
    /// Decode a whole file. A trailing partial frame (a run killed mid-write) is
    /// dropped, not an error — that is the normal shape of a wall-clocked run's
    /// movie.
    pub fn read(path: impl AsRef<Path>) -> std::io::Result<Self> {
        let bytes = std::fs::read(path.as_ref())?;
        Self::parse(&bytes)
    }

    pub fn parse(b: &[u8]) -> std::io::Result<Self> {
        let err = |m: String| std::io::Error::new(std::io::ErrorKind::InvalidData, m);
        let mut o = 0usize;
        let take = |o: &mut usize, n: usize| -> std::io::Result<&[u8]> {
            if *o + n > b.len() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    format!("truncated header at byte {o}"),
                ));
            }
            let s = &b[*o..*o + n];
            *o += n;
            Ok(s)
        };
        if take(&mut o, 8)? != MAGIC {
            return Err(err("not a .cfdmovie (bad magic)".into()));
        }
        let u32_at = |o: &mut usize| -> std::io::Result<u32> {
            Ok(u32::from_le_bytes(take(o, 4)?.try_into().expect("4 bytes")))
        };
        let f64_at = |o: &mut usize| -> std::io::Result<f64> {
            Ok(f64::from_le_bytes(take(o, 8)?.try_into().expect("8 bytes")))
        };
        let version = u32_at(&mut o)?;
        if version != VERSION {
            return Err(err(format!("unsupported .cfdmovie version {version}")));
        }
        let _flags = u32_at(&mut o)?;
        let dims = [u32_at(&mut o)? as usize, u32_at(&mut o)? as usize, u32_at(&mut o)? as usize];
        let mut bounds_lo = [0.0; 3];
        let mut bounds_hi = [0.0; 3];
        for v in bounds_lo.iter_mut() {
            *v = f64_at(&mut o)?;
        }
        for v in bounds_hi.iter_mut() {
            *v = f64_at(&mut o)?;
        }
        let n_fields = u32_at(&mut o)? as usize;
        let mut field_names = Vec::with_capacity(n_fields);
        for _ in 0..n_fields {
            let l = u32_at(&mut o)? as usize;
            let s = String::from_utf8(take(&mut o, l)?.to_vec())
                .map_err(|e| err(format!("field name is not UTF-8: {e}")))?;
            field_names.push(s);
        }
        let ml = u32_at(&mut o)? as usize;
        let meta_s = String::from_utf8(take(&mut o, ml)?.to_vec())
            .map_err(|e| err(format!("meta is not UTF-8: {e}")))?;
        let meta: Vec<(String, String)> = meta_s
            .lines()
            .filter_map(|l| l.split_once(" = "))
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect();

        let n_cells = dims[0] * dims[1] * dims[2];
        let vals = n_cells * n_fields;
        let frame_bytes = 4 + 8 + 8 + 4 * vals;
        let mut frames = Vec::new();
        while o + frame_bytes <= b.len() {
            let s = u32::from_le_bytes(b[o..o + 4].try_into().expect("4 bytes"));
            if s != FRAME_SENTINEL {
                return Err(err(format!("bad frame sentinel {s:#x} at byte {o}")));
            }
            let step = u64::from_le_bytes(b[o + 4..o + 12].try_into().expect("8 bytes"));
            let time = f64::from_le_bytes(b[o + 12..o + 20].try_into().expect("8 bytes"));
            let mut v = Vec::with_capacity(vals);
            for m in 0..vals {
                let p = o + 20 + 4 * m;
                v.push(f32::from_le_bytes(b[p..p + 4].try_into().expect("4 bytes")));
            }
            frames.push((step, time, v));
            o += frame_bytes;
        }
        Ok(Self { dims, bounds_lo, bounds_hi, field_names, meta, frames })
    }

    /// One field of one frame as a `[nk][nj][ni]`-ordered slice.
    pub fn field(&self, frame: usize, name: &str) -> Option<&[f32]> {
        let fi = self.field_names.iter().position(|n| n == name)?;
        let n_cells = self.dims[0] * self.dims[1] * self.dims[2];
        let (_, _, v) = self.frames.get(frame)?;
        v.get(fi * n_cells..(fi + 1) * n_cells)
    }

    pub fn meta_get(&self, key: &str) -> Option<&str> {
        self.meta.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::IdealGas;
    use field_efvm_solver::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    };
    use field_efvm_state::PrimVar;
    use field_core::{FieldData, FvMesh, UniformMesh, UniformMeshConfig, Vec3};

    fn mesh_cfg(nx: usize, ny: usize) -> UniformMeshConfig {
        UniformMeshConfig {
            nx,
            ny,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 1.0, 1.0 / nx as f64],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    /// A smooth-but-not-uniform initial state, so no diagnostic is identically
    /// zero and a perturbation would be visible.
    fn init_fn() -> impl Fn(Vec3) -> field_efvm_state::ConsVar + Copy {
        let eos = IdealGas::air();
        move |x: Vec3| {
            let s = 1.0 + 0.2 * (6.0 * x[0]).sin() * (4.0 * x[1]).cos();
            eos.prim_to_cons(&PrimVar::new(s, 40.0, 10.0, 0.0, 1.0e5 * s, 348.4))
        }
    }

    fn app_with(dir: &Path, movie: Option<MovieConfig>) -> App {
        let mut app = App::new();
        app.add_plugins(field_core::FieldDefaultPlugins { mesh: mesh_cfg(8, 6) })
            .add_plugins(CfdStatePlugin::new(init_fn()))
            .add_plugins(IdealGasPlugin)
            .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::default())
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig::default()));
        if let Some(mut cfg) = movie {
            cfg.path = dir.join(cfg.path);
            app.add_plugins(MovieWriterPlugin::<UniformMesh>::new(cfg));
        }
        app.prepare();
        app
    }

    fn final_state(app: &App) -> Vec<u64> {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        // Compare *bit patterns*: a movie that moved the answer by one ULP is
        // still a movie that moved the answer.
        s.u.iter()
            .flat_map(|u| {
                [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(|x| x.to_bits())
            })
            .collect()
    }

    /// **The gate.** Recording a movie does not move the solution: the final
    /// state is bit-for-bit identical with and without the plugin.
    #[test]
    fn recording_does_not_move_the_solution() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let dir = std::env::temp_dir().join(format!("cfdmovie-gate-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        let mut plain = app_with(&dir, None);
        let mut taped =
            app_with(&dir, Some(MovieConfig::new("gate.cfdmovie").every_steps(1)));
        for _ in 0..12 {
            plain.run();
            taped.run();
        }
        let a = final_state(&plain);
        let b = final_state(&taped);
        assert_eq!(a.len(), b.len());
        assert!(a == b, "movie recording perturbed the solution");

        // ... and the recorded final frame is exactly the f32 image of that
        // state, so the movie is a view of the run and not a recomputation.
        taped.run_cleanup();
        let m = MovieFile::read(dir.join("gate.cfdmovie")).unwrap();
        assert_eq!(m.dims, [8, 6, 1]);
        let (step, _t, _) = m.frames.last().unwrap();
        assert_eq!(*step, 4, "12 runs of RK3 is 4 completed steps");
        let rho = m.field(m.frames.len() - 1, "density").unwrap();
        let mesh = taped.get_resource_ref::<UniformMesh>().unwrap();
        let reg = taped.get_resource_ref::<FieldRegistry>().unwrap();
        let st = reg.get::<CfdState>().unwrap();
        for j in 0..6 {
            for i in 0..8 {
                let want = st.u[mesh.idx(i, j, 0)].rho as f32;
                assert_eq!(rho[j * 8 + i], want, "cell ({i},{j})");
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// One frame per *completed* step, never one per RK substage, and the
    /// explicit capture fills in the initial condition and the final state
    /// without duplicating a step the schedule already took.
    #[test]
    fn cadence_counts_completed_steps() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let dir = std::env::temp_dir().join(format!("cfdmovie-cad-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut app = app_with(&dir, Some(MovieConfig::new("cad.cfdmovie").every_steps(2)));
        assert!(capture_movie_frame::<UniformMesh>(&app), "initial condition");
        for _ in 0..15 {
            app.run(); // 5 completed steps
        }
        assert!(capture_movie_frame::<UniformMesh>(&app), "step 5 is not a multiple of 2");
        assert!(!capture_movie_frame::<UniformMesh>(&app), "step 5 twice is one frame");
        app.run_cleanup();
        let m = MovieFile::read(dir.join("cad.cfdmovie")).unwrap();
        let steps: Vec<u64> = m.frames.iter().map(|f| f.0).collect();
        assert_eq!(steps, vec![0, 2, 4, 5], "frames {steps:?}");
        assert_eq!(m.field_names, vec!["density", "pressure", "mach", "schlieren"]);
        assert!(m.frames.iter().all(|f| f.1 >= 0.0));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// `EveryDt` fires on physical time, at most once per step, and does not
    /// then fire on every step trying to catch up after an overshoot.
    #[test]
    fn every_dt_fires_on_physical_time() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let dir = std::env::temp_dir().join(format!("cfdmovie-dt-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // The CFL step on this mesh is ~4.6e-5, so 2e-4 is several steps per
        // frame: enough frames to be a cadence, far fewer than one per step.
        let dt = 2e-4;
        let mut app = app_with(&dir, Some(MovieConfig::new("dt.cfdmovie").every_dt(dt)));
        for _ in 0..90 {
            app.run(); // 30 completed steps
        }
        app.run_cleanup();
        let m = MovieFile::read(dir.join("dt.cfdmovie")).unwrap();
        let times: Vec<f64> = m.frames.iter().map(|f| f.1).collect();
        assert!(times.len() >= 4, "times {times:?}");
        assert!(times.len() < 20, "every_dt recorded (nearly) every step: {times:?}");
        // Each frame lands in a later dt-interval than the one before it: the
        // cadence is "one frame per dt of physical time", not "one per step
        // until it has caught up".
        for w in times.windows(2) {
            let (a, b) = ((w[0] / dt).floor(), (w[1] / dt).floor());
            assert!(b > a, "frames at {w:?} share the dt-interval {a}");
        }
        let steps: Vec<u64> = m.frames.iter().map(|f| f.0).collect();
        assert!(steps.windows(2).all(|w| w[0] < w[1]), "steps {steps:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The header carries the geometry a renderer needs to put the picture to
    /// scale, plus the host that did the arithmetic.
    #[test]
    fn header_carries_extent_and_provenance() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let dir = std::env::temp_dir().join(format!("cfdmovie-hdr-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let cfg = MovieConfig::new("hdr.cfdmovie")
            .every_steps(1)
            .with_fields(vec![MovieField::Density, MovieField::Solid])
            .with_meta(MovieMeta::new("a title").with("flux", "hllc"));
        let mut app = app_with(&dir, Some(cfg));
        for _ in 0..3 {
            app.run(); // SSP-RK3: three substages make one completed step
        }
        app.run_cleanup();
        let m = MovieFile::read(dir.join("hdr.cfdmovie")).unwrap();
        assert_eq!(m.field_names, vec!["density", "solid"]);
        assert_eq!(m.bounds_lo[0], 0.0);
        assert!((m.bounds_hi[0] - 1.0).abs() < 1e-12, "{:?}", m.bounds_hi);
        assert!((m.bounds_hi[1] - 1.0).abs() < 1e-12);
        assert_eq!(m.meta_get("title"), Some("a title"));
        assert_eq!(m.meta_get("flux"), Some("hllc"));
        assert!(m.meta_get("host").is_some_and(|h| !h.is_empty()));
        assert!(m.meta_get("arch").is_some_and(|a| a.contains('-')));
        // No solid mask registered ⇒ every cell reports fluid.
        assert!(m.field(0, "solid").unwrap().iter().all(|&v| v == 0.0));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// `|∇ρ|` on a field with a known analytic gradient, and a degenerate axis
    /// that contributes nothing.
    #[test]
    fn schlieren_is_the_density_gradient_magnitude() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mesh = UniformMesh::from_config(&mesh_cfg(16, 12));
        let eos = IdealGas::air();
        let mut state = CfdState::default();
        state.resize(mesh.n_cells_total());
        // rho = 2 + 3x + 5y over the whole array, ghosts included, so the
        // centred difference is exact: |grad rho| = sqrt(9 + 25).
        let [ti, tj, tk] = mesh.total_dims();
        for kr in 0..tk {
            for jr in 0..tj {
                for ir in 0..ti {
                    let c = mesh.idx_raw(ir, jr, kr);
                    let p = mesh.cell_centroid(c);
                    state.u[c] =
                        eos.prim_to_cons(&PrimVar::new(2.0 + 3.0 * p[0] + 5.0 * p[1], 0.0, 0.0, 0.0, 1e5, 348.4));
                }
            }
        }
        let want = (9.0f64 + 25.0).sqrt();
        for (i, j) in [(0usize, 0usize), (8, 6), (15, 11)] {
            let g = grad_rho_mag(&mesh, &state, i, j, 0);
            assert!((g - want).abs() < 1e-9, "cell ({i},{j}): {g} vs {want}");
        }
        // nz = 1 is degenerate: the z term is skipped, not differenced against
        // a ghost mirror.
        assert_eq!(mesh.dims()[2], 1);
    }

    /// A truncated trailing frame is dropped, and garbage is refused.
    #[test]
    fn reader_tolerates_truncation_and_rejects_garbage() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let dir = std::env::temp_dir().join(format!("cfdmovie-trunc-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.cfdmovie");
        let mut app = app_with(&dir, Some(MovieConfig::new("t.cfdmovie").every_steps(1)));
        for _ in 0..6 {
            app.run();
        }
        app.run_cleanup();
        let whole = std::fs::read(&p).unwrap();
        let full = MovieFile::parse(&whole).unwrap();
        assert_eq!(full.frames.len(), 2);
        // Chop 7 bytes off the last frame.
        let cut = MovieFile::parse(&whole[..whole.len() - 7]).unwrap();
        assert_eq!(cut.frames.len(), 1, "a partial frame is dropped, not decoded");
        assert!(MovieFile::parse(b"not a movie at all").is_err());
        let mut bad = whole.clone();
        let frame_bytes = 4 + 8 + 8 + 4 * (8 * 6) * 4; // sentinel+step+time + 4 fields
        let hdr = whole.len() - 2 * frame_bytes;
        bad[hdr] ^= 0xFF; // corrupt the first frame's sentinel
        assert!(MovieFile::parse(&bad).is_err(), "a bad sentinel is an error");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
