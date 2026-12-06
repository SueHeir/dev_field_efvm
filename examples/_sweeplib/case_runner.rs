//! Crash-safe case runner — the **Rust half** of `examples/_sweeplib/`.
//!
//! This module exists to kill one specific failure mode. Between 2026-12-04 and
//! 2026-12-05 thirteen `cfd` goals in this repo died with
//!
//!     no STATUS line; timed out or crashed
//!
//! which means the reviewer got *nothing* — not a FAIL, not a partial table, not
//! even the name of the case that was in flight. Work that had already finished
//! was lost with it. The cure is not "run faster"; it is to make a finished case
//! impossible to lose and an unfinished case impossible to misreport.
//!
//! Five mechanics, each harvested from an implementation in this repo that
//! already worked:
//!
//! 1. **A STATUS line before the run.** [`status_start`] prints the case
//!    identity as the first line of output, *before* any compute. A log
//!    truncated by `kill -9` still names the case that was running.
//!    *Source: `bench_riemann_suite/main.rs` (`--case`), which added it after two
//!    attempts at that goal died with exactly this symptom.*
//!
//! 2. **A hard per-case wall clock that is recorded, not just enforced.**
//!    [`WallCap`] is polled from the time loop; a case that trips it stops where
//!    it is and reports [`Stop::WallClock`].
//!    *Source: both `bench_carbuncle` binaries and `bench_riemann_suite`.*
//!
//! 3. **WITHHELD, never PASS.** [`verdict`] is the single place that decides a
//!    case's label, and it **cannot** return `PASS` for a case that did not run
//!    to completion. A capped case is `WITHHELD`, so it can never be quoted as a
//!    result. A breach of the band is still a `FAIL` whether or not the budget
//!    finished — an instability that has already been observed does not become
//!    unobserved.
//!    *Source: the verdict blocks of `quirk_duct.rs` / `cylinder_carbuncle.rs`
//!    (which called it `INCOMPLETE`) and `bench_riemann_suite`'s gate (which
//!    called it `WITHHELD`). One name now, because two names for one state is
//!    how a withheld case gets quoted as a pass.*
//!
//! 4. **Per-case JSON written atomically the instant the case finishes.**
//!    [`write_case_json`] writes a dotfile beside the target and `rename(2)`s it
//!    into place. `rename` within a directory is atomic, so a reader — the
//!    `--plot` stage, or `mac-run --pull` racing a kill — sees either the
//!    previous file or the complete new one, never a half-written record.
//!    *Source: `bench_riemann_suite/main.rs::write_case`. The `bench_carbuncle`
//!    binaries used a plain `fs::write`, which is exactly the hole this closes.*
//!
//! 5. **Provenance on every record.** [`host`] and [`target`] stamp the machine
//!    into the JSON, because a timing number without a host is not a
//!    measurement. [`timing`] turns a (steps, wall, cells) triple into the
//!    `us_per_step` / `us_per_cell_step` figures the `--anchor` stage projects
//!    the rest of the matrix from.
//!    *Source: `CARB_TARGET` in `bench_carbuncle`, `MAC_RUN_HOST` in both.*
//!
//! Deliberately NOT here: anything that decides a band, a physical constant, or
//! what a case measures. This module cannot change a result; it can only decide
//! whether a result survives and what it is allowed to be called.
//!
//! Used as a source module rather than a crate, because the examples are
//! `[[bin]]` targets of the root package:
//!
//! ```ignore
//! #[path = "../_sweeplib/case_runner.rs"]
//! mod case_runner;
//! use case_runner::{arg, host, target, verdict, write_case_json, Stop, WallCap};
//! ```
//!
//! Each binary uses only part of this surface, so `dead_code` is expected and
//! allowed at the module level rather than papered over at each item.

#![allow(dead_code)]

use std::time::Instant;

#[path = "../../crates/cfd_output/src/wallclock.rs"]
mod wallclock;

// ─── Argument parsing ───────────────────────────────────────────────────────

/// `--name value` from the process argv, or `default`.
///
/// Positional, order-independent, and unknown flags are ignored — the same
/// deliberately tiny contract the example binaries already had. If a flag
/// appears more than once, the last occurrence wins so harness-appended flags
/// (such as `--json` and `--max-seconds`) cannot be shadowed by earlier args.
pub fn arg(name: &str, default: &str) -> String {
    arg_opt(name).unwrap_or_else(|| default.to_string())
}

/// `--name value`, or `None` if the flag is absent (last occurrence wins).
pub fn arg_opt(name: &str) -> Option<String> {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .enumerate()
        .skip(1)
        .rev()
        .find(|(_, a)| a.as_str() == name)
        .and_then(|(i, _)| args.get(i + 1))
        .cloned()
}

/// Whether a valueless `--flag` is present.
pub fn flag(name: &str) -> bool {
    std::env::args().any(|a| a == name)
}

// ─── Provenance ─────────────────────────────────────────────────────────────

/// The machine this case ran on.
///
/// `MAC_RUN_HOST` is exported by `~/projects/fleet/bin/mac-run`; falling back to
/// `/etc/hostname` covers the local `qsub` path, and `"local"` covers neither
/// being available. Recorded in every JSON: a wall-clock number whose host is
/// unknown cannot be compared with anything.
pub fn host() -> String {
    std::env::var("MAC_RUN_HOST")
        .ok()
        .filter(|s| !s.trim().is_empty())
        .or_else(|| {
            std::fs::read_to_string("/etc/hostname")
                .ok()
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
        })
        .unwrap_or_else(|| "local".to_string())
}

/// The target triple-ish string for this case.
///
/// `CFD_SWEEP_TARGET` is what `sweeplib.py` exports (`<uname -m>-<uname -s>`);
/// `CARB_TARGET` is the name `bench_carbuncle`'s own driver used before this
/// module existed and is still honoured so a JSON written by either driver
/// reads the same. Falling back to `ARCH-OS` means the field is never empty.
pub fn target() -> String {
    for key in ["CFD_SWEEP_TARGET", "CARB_TARGET"] {
        if let Ok(v) = std::env::var(key) {
            if !v.trim().is_empty() {
                return v;
            }
        }
    }
    format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS)
}

// ─── The hard per-case wall clock ───────────────────────────────────────────

/// A hard per-case wall-clock cap, polled from the time loop.
///
/// This is cooperative on purpose. A thread that kills the process at the cap
/// would leave no JSON at all, which is the failure this whole module exists to
/// prevent; the harness-level `timeout` in `sweeplib.py` is the involuntary
/// backstop for a loop that has genuinely wedged. Poll this once per step and a
/// case that is merely *slow* still writes a complete, correctly-labelled
/// record.
pub struct WallCap {
    t0: Instant,
    /// Seconds. Zero or negative disables the cap.
    limit: f64,
}

impl WallCap {
    /// Start the clock. `max_seconds <= 0` means "no cap".
    pub fn start(max_seconds: f64) -> Self {
        Self {
            t0: Instant::now(),
            limit: max_seconds,
        }
    }

    /// Seconds since [`WallCap::start`].
    pub fn elapsed(&self) -> f64 {
        self.t0.elapsed().as_secs_f64()
    }

    /// The configured cap in seconds (0 = none).
    pub fn limit(&self) -> f64 {
        self.limit
    }

    /// True once the cap has been reached. Always false when there is no cap.
    pub fn expired(&self) -> bool {
        Self::cap_reached(self.elapsed(), self.limit)
    }

    fn cap_reached(elapsed_s: f64, limit_s: f64) -> bool {
        // `wallclock::cap_exceeded` uses strict `>` (`elapsed_s > cap_s`), whereas
        // `WallCap::expired` treats `elapsed >= limit` as expired for a positive
        // finite limit. Preserve the equality-at-cap boundary explicitly.
        wallclock::cap_exceeded(elapsed_s, limit_s)
            || (limit_s > 0.0 && limit_s.is_finite() && elapsed_s == limit_s)
    }

    /// Poll from the time loop. Returns `Some(Stop::WallClock)` and prints the
    /// reason once the cap is reached, so the call site reads
    ///
    /// ```ignore
    /// if let Some(s) = cap.trip(step, steps) { stop = s; break; }
    /// ```
    ///
    /// and cannot forget to record *why* it stopped.
    pub fn trip(&self, step: u64, steps: u64) -> Option<Stop> {
        if !self.expired() {
            return None;
        }
        println!(
            "# HARD WALL CLOCK hit at {:.1} s after {step} of {steps} steps; \
             diagnosing the state as it stands",
            self.elapsed()
        );
        Some(Stop::WallClock)
    }
}

// ─── Why the run stopped ────────────────────────────────────────────────────

/// Why a case's time loop stopped. Written into every case JSON, because a case
/// that stopped early and does not say so is indistinguishable from one that
/// finished.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stop {
    /// Ran the whole declared budget (step count, or final time). The **only**
    /// reason [`verdict`] will score as `PASS`.
    Complete,
    /// Hit the per-case cap. Reported `WITHHELD`.
    WallClock,
    /// Density or pressure left the physical set, or went non-finite.
    Nonphysical,
}

impl Stop {
    /// The string written to JSON and to the STATUS line.
    ///
    /// `"steps_complete"` and `"wall_clock"` are the spellings the committed
    /// `bench_carbuncle` records already use. They are kept verbatim so this
    /// change re-prints the same JSON, rather than renaming a field and calling
    /// the diff a no-op.
    pub fn key(self) -> &'static str {
        match self {
            Stop::Complete => "steps_complete",
            Stop::WallClock => "wall_clock",
            Stop::Nonphysical => "nonphysical",
        }
    }

    /// Whether the case ran its declared budget to the end.
    pub fn is_complete(self) -> bool {
        self == Stop::Complete
    }
}

// ─── The verdict, in one place ──────────────────────────────────────────────

pub const PASS: &str = "PASS";
pub const FAIL: &str = "FAIL";
/// A case that was cut short. **Never** a pass, never a widened band.
pub const WITHHELD: &str = "WITHHELD";

/// Classify a case. The single rule, stated once:
///
/// * `breached` → `FAIL`, finished or not. An instability that has already been
///   observed does not become unobserved by running longer; the steady state it
///   is heading for is worse, not better.
/// * otherwise, inside the band **and** [`Stop::Complete`] → `PASS`.
/// * otherwise → `WITHHELD`. The band was not breached, but the question was
///   not asked for long enough to answer it.
///
/// The third branch is the load-bearing one. Without it, a case that ran out of
/// wall clock before the instability had time to grow prints `PASS`, and a
/// timeout silently becomes evidence. `sweeplib.py` re-applies the same rule on
/// the reading side, so a stale or hand-edited JSON claiming `PASS` with a
/// non-completing `stop_reason` is still downgraded.
pub fn verdict(breached: bool, stop: Stop) -> &'static str {
    if breached {
        FAIL
    } else if stop.is_complete() {
        PASS
    } else {
        WITHHELD
    }
}

// ─── STATUS lines ───────────────────────────────────────────────────────────

/// Print the case identity **before** any compute.
///
/// This is the line whose absence the fleet reports as "no STATUS line; timed
/// out or crashed". Printing it first means that message can only ever mean
/// "the process died before it started", which is a different and much rarer
/// bug than "the process died somewhere in a matrix of 17 cases".
///
/// `detail` carries whatever identifies the case beyond its id — resolution,
/// flux, Mach, the step budget.
pub fn status_start(case_id: &str, detail: &str) {
    println!("STATUS: start {case_id} {detail} host={}", host());
    // The run may be minutes of silence; without an explicit flush a pipe can
    // still be holding this line when the process is killed.
    flush();
}

/// Print the outcome as a single greppable line, immediately after the JSON has
/// been written.
pub fn status_done(case_id: &str, verdict: &str, stop: Stop, detail: &str) {
    println!(
        "STATUS: done {case_id} verdict={verdict} stop_reason={} {detail}",
        stop.key()
    );
    flush();
}

/// A free-form STATUS line, for progress that is neither a start nor a finish.
pub fn status(msg: &str) {
    println!("STATUS: {msg}");
    flush();
}

fn flush() {
    use std::io::Write as _;
    let _ = std::io::stdout().flush();
}

// ─── Timing, for the --anchor stage ─────────────────────────────────────────

/// Per-case cost figures.
///
/// `us_per_cell_step` is the transferable one: it is roughly constant across a
/// benchmark's resolutions, so one measured case lets `sweeplib.py --anchor`
/// project the cost of the whole matrix before the matrix is launched. That
/// projection is the point — the goals that died here launched matrices nobody
/// had costed.
#[derive(Clone, Copy, Debug)]
pub struct Timing {
    pub wall_seconds: f64,
    pub steps: u64,
    pub cells: u64,
    pub us_per_step: f64,
    pub us_per_cell_step: f64,
}

/// Build the timing figures. Guards against a zero step count (a case killed in
/// its first step) rather than emitting `inf`, which no JSON parser accepts.
pub fn timing(wall_seconds: f64, steps: u64, cells: u64) -> Timing {
    let per_step = if steps > 0 {
        wall_seconds * 1e6 / steps as f64
    } else {
        0.0
    };
    let per_cell_step = if steps > 0 && cells > 0 {
        per_step / cells as f64
    } else {
        0.0
    };
    Timing {
        wall_seconds,
        steps,
        cells,
        us_per_step: per_step,
        us_per_cell_step: per_cell_step,
    }
}

impl Timing {
    /// The JSON fragment every bench emits identically, so `--anchor` can read
    /// any bench's records without knowing what the bench measures.
    ///
    /// Emitted as complete `"key": value,` lines (with a trailing comma) to be
    /// spliced into a hand-built object, which is how both source benchmarks
    /// already write their JSON.
    pub fn json_fields(&self) -> String {
        format!(
            "  \"wall_seconds\": {:.3},\n  \"steps_done\": {},\n  \"cells\": {},\n  \
             \"us_per_step\": {:.4},\n  \"us_per_cell_step\": {:.6},\n",
            self.wall_seconds, self.steps, self.cells, self.us_per_step, self.us_per_cell_step
        )
    }
}

// ─── Atomic per-case JSON ───────────────────────────────────────────────────

static TMP_COUNTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Write a case record so that it cannot be observed half-written.
///
/// The body goes to a unique same-directory temp file
/// (`<dir>/.<name>.<pid>.<nanos>.<seq>.tmp`, created exclusively with
/// `O_CREAT | O_EXCL`), is synced, and is then `rename(2)`d onto the target
/// path. Within one directory `rename` is atomic, so every reader — `--plot`,
/// `--gate`, or `mac-run --pull` running concurrently with a kill — sees either
/// nothing/the old file or the whole new one, and concurrent writers targeting
/// the same path never race on a shared temp filename. A plain `fs::write`
/// truncates first and can be caught with zero bytes on disk, which reads
/// downstream as "unparseable JSON" and loses a case that had in fact succeeded.
///
/// Call this the *moment* the case's numbers exist, before printing tables,
/// before writing CSVs, before anything else that can panic. Returns the path
/// written so the caller can log it.
///
/// Panics on failure, deliberately: a case whose evidence could not be stored
/// must not exit 0.
pub fn write_case_json(path: &str, body: &str) -> std::path::PathBuf {
    use std::io::Write as _;
    use std::sync::atomic::Ordering;

    let p = std::path::Path::new(path).to_path_buf();
    let dir = p.parent().filter(|d| !d.as_os_str().is_empty());
    if let Some(d) = dir {
        std::fs::create_dir_all(d)
            .unwrap_or_else(|e| panic!("cannot create output directory {}: {e}", d.display()));
    }
    let name = p
        .file_name()
        .unwrap_or_else(|| panic!("--json path {path} has no file name"))
        .to_string_lossy()
        .to_string();
    let pid = std::process::id();
    let mut attempt = 0u32;
    let (tmp, mut file) = loop {
        let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let tmp_name = format!(".{name}.{pid}.{nanos}.{seq}.tmp");
        let candidate = match dir {
            Some(d) => d.join(&tmp_name),
            None => std::path::PathBuf::from(&tmp_name),
        };
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            Ok(f) => break (candidate, f),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && attempt < 64 => {
                attempt += 1;
                continue;
            }
            Err(e) => panic!("cannot create temp file {}: {e}", candidate.display()),
        }
    };
    if let Err(e) = file.write_all(body.as_bytes()).and_then(|()| file.sync_all()) {
        drop(file);
        let _ = std::fs::remove_file(&tmp);
        panic!("cannot write {}: {e}", tmp.display());
    }
    drop(file);
    if let Err(e) = std::fs::rename(&tmp, &p) {
        let _ = std::fs::remove_file(&tmp);
        panic!(
            "cannot rename {} onto {}: {e}",
            tmp.display(),
            p.display()
        );
    }
    p
}

#[cfg(test)]
mod tests {
    use super::WallCap;

    #[test]
    fn cap_reached_preserves_equality_at_cap_and_disabled_limits() {
        assert!(!WallCap::cap_reached(9.999, 10.0));
        assert!(WallCap::cap_reached(10.0, 10.0));
        assert!(WallCap::cap_reached(10.001, 10.0));

        assert!(!WallCap::cap_reached(0.0, 0.0));
        assert!(!WallCap::cap_reached(10.0, 0.0));
        assert!(!WallCap::cap_reached(10.0, -1.0));
        assert!(!WallCap::cap_reached(10.0, f64::INFINITY));
        assert!(!WallCap::cap_reached(10.0, f64::NEG_INFINITY));
        assert!(!WallCap::cap_reached(10.0, f64::NAN));
    }
}
