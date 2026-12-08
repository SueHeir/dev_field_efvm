//! **The case record.** Harvested from `examples/bench_riemann_suite`, which was
//! written after twelve fleet CFD goals died with *"no STATUS line; timed out or
//! crashed"* — every one of them having done its science first, several leaving
//! no machine-readable trace of what they had finished.
//!
//! Four mechanisms, each of which addresses one way a finished case vanishes:
//!
//! 1. [`StopReason`] — why the time loop stopped, written into every record, so
//!    a short case is *visibly* short instead of silently scored.
//! 2. [`RunGuard`] — a hard wall-clock cap checked before every step, so the cap
//!    is an upper bound on the loop rather than a suggestion, and the case ends
//!    with a record instead of a kill.
//! 3. [`write_atomic`] — temp name then rename, so a reader never sees a
//!    half-written file even if the process is killed mid-write.
//! 4. [`status!`] — a `STATUS:` line printed *before* the run and again after,
//!    flushed immediately, so a log truncated by a kill still names the case
//!    that was in flight.
//!
//! None of it is CFD-specific; it is the harness every long benchmark in this
//! repository needs, which is why it lives here rather than in one example.

use std::fmt;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

// ─── Why the loop stopped ────────────────────────────────────────────────────

/// Why a case's time loop stopped. Written into every case record so no case can
/// be silently short.
///
/// The string keys are a **wire format**: `bench_riemann_suite`'s gate reads them
/// back out of the case JSON and decides PASS / FAIL / WITHHELD from them. Do not
/// rename a key without migrating the readers.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum StopReason {
    /// Reached the requested output time. The only reason a gate should score.
    #[default]
    ReachedTOut,
    /// Hit the [`RunGuard`] wall-clock cap. Report WITHHELD, never PASS/FAIL —
    /// the case did not run the physics it was asked to run.
    WallClockCap,
    /// Ran out of the declared step budget before reaching the output time. Also
    /// WITHHELD: same situation as the wall cap, different budget.
    MaxSteps,
    /// Density or pressure left the physical set, or went non-finite. FAIL.
    Positivity,
}

impl StopReason {
    /// The wire key written into case records.
    pub fn key(self) -> &'static str {
        match self {
            StopReason::ReachedTOut => "reached_t_out",
            StopReason::WallClockCap => "wall_clock_cap",
            StopReason::MaxSteps => "max_steps",
            StopReason::Positivity => "positivity_violation",
        }
    }

    /// Parse a wire key back. `None` for anything unrecognised — an unknown
    /// `stop_reason` must be an error at the gate, not a silent default.
    pub fn from_key(key: &str) -> Option<Self> {
        match key {
            "reached_t_out" => Some(StopReason::ReachedTOut),
            "wall_clock_cap" => Some(StopReason::WallClockCap),
            "max_steps" => Some(StopReason::MaxSteps),
            "positivity_violation" => Some(StopReason::Positivity),
            _ => None,
        }
    }

    /// Did the case actually run the physics it was asked to run? Only a
    /// [`ReachedTOut`](StopReason::ReachedTOut) case is scoreable.
    pub fn is_scoreable(self) -> bool {
        self == StopReason::ReachedTOut
    }

    /// Did the case stop because it ran out of budget (so: WITHHELD, not FAIL)?
    pub fn is_budget_stop(self) -> bool {
        matches!(self, StopReason::WallClockCap | StopReason::MaxSteps)
    }
}

impl fmt::Display for StopReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.key())
    }
}

// ─── The guard around one case's time loop ───────────────────────────────────

/// A hard wall-clock (and optional step) cap around one case, carrying the
/// [`StopReason`] the case will record.
///
/// Call [`should_continue`](RunGuard::should_continue) **before every step**. It
/// returns `false` and latches the reason as soon as a budget is spent, so the
/// loop exits with a record rather than being killed with none.
///
/// ```
/// use field_efvm_output::bench::{RunGuard, StopReason};
/// let mut g = RunGuard::new(f64::INFINITY).with_max_steps(3);
/// let mut steps = 0;
/// while g.should_continue() {
///     steps += 1;
///     g.completed_step();
/// }
/// assert_eq!(steps, 3);
/// assert_eq!(g.stop_reason(), StopReason::MaxSteps);
/// ```
pub struct RunGuard {
    start: Instant,
    cap_s: f64,
    max_steps: Option<u64>,
    steps: u64,
    stop: StopReason,
    stopped: bool,
}

impl RunGuard {
    /// Start the clock. `cap_s <= 0` or non-finite means *no* wall-clock cap.
    pub fn new(cap_s: f64) -> Self {
        Self {
            start: Instant::now(),
            cap_s: if cap_s > 0.0 && cap_s.is_finite() { cap_s } else { f64::INFINITY },
            max_steps: None,
            steps: 0,
            stop: StopReason::ReachedTOut,
            stopped: false,
        }
    }

    /// Also cap the number of completed steps.
    pub fn with_max_steps(mut self, max_steps: u64) -> Self {
        self.max_steps = Some(max_steps);
        self
    }

    /// Seconds since the guard was created.
    pub fn elapsed_s(&self) -> f64 {
        self.start.elapsed().as_secs_f64()
    }

    /// Completed steps counted so far.
    pub fn steps(&self) -> u64 {
        self.steps
    }

    /// The wall-clock cap in force (`f64::INFINITY` when uncapped).
    pub fn cap_s(&self) -> f64 {
        self.cap_s
    }

    /// Call after each completed step.
    pub fn completed_step(&mut self) {
        self.steps += 1;
    }

    /// May the loop take another step? Checked **before** the step, so a cap is a
    /// genuine upper bound on the loop and not a post-hoc observation.
    pub fn should_continue(&mut self) -> bool {
        if self.stopped {
            return false;
        }
        if crate::wallclock::cap_exceeded(self.elapsed_s(), self.cap_s) {
            self.stop_with(StopReason::WallClockCap);
            return false;
        }
        if self.max_steps.is_some_and(|m| self.steps >= m) {
            self.stop_with(StopReason::MaxSteps);
            return false;
        }
        true
    }

    /// Latch a stop reason (positivity, say). The **first** reason latched wins,
    /// so a budget stop cannot overwrite a physics failure or vice versa.
    pub fn stop_with(&mut self, reason: StopReason) {
        if !self.stopped {
            self.stop = reason;
            self.stopped = true;
        }
    }

    /// Has a stop been latched?
    pub fn stopped(&self) -> bool {
        self.stopped
    }

    /// The reason to record. [`ReachedTOut`](StopReason::ReachedTOut) when the
    /// loop ended on its own terms.
    pub fn stop_reason(&self) -> StopReason {
        self.stop
    }
}

// ─── Writing a record that is never half-read ────────────────────────────────

/// Write `body` to `dir/name` **atomically**: to a temp sibling first, then
/// `rename`. A reader therefore sees either the previous file or the complete new
/// one, never a truncated one, even if the process is killed mid-write.
///
/// `rename(2)` is atomic within a directory, which is why the temp file is a
/// sibling (a `/tmp` staging file would make this a cross-device copy and lose
/// the guarantee).
pub fn write_atomic(dir: &Path, name: &str, body: &str) -> std::io::Result<PathBuf> {
    std::fs::create_dir_all(dir)?;
    let final_path = dir.join(name);
    let tmp = dir.join(format!(".{name}.tmp"));
    // Write, flush and close before the rename, so the rename publishes bytes
    // that have actually left this process.
    {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(body.as_bytes())?;
        f.flush()?;
    }
    match std::fs::rename(&tmp, &final_path) {
        Ok(()) => Ok(final_path),
        Err(e) => {
            let _ = std::fs::remove_file(&tmp);
            Err(e)
        }
    }
}

/// The temp path [`write_atomic`] would use for `name`. Exposed so a test (or a
/// cleanup pass) can name the file that must never be left behind.
pub fn atomic_tmp_path(dir: &Path, name: &str) -> PathBuf {
    dir.join(format!(".{name}.tmp"))
}

// ─── JSON for numeric arrays that may be pathological ────────────────────────

/// A JSON array of `f64`, with non-finite values emitted as **strings**.
///
/// JSON has no `NaN` or `Infinity`. Writing them bare produces a file no parser
/// will read, which destroys the record of exactly the run that most needed one;
/// quoting them keeps the record parseable and the pathology visible.
pub fn json_arr(v: &[f64]) -> String {
    let mut s = String::with_capacity(v.len() * 20 + 2);
    s.push('[');
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        if x.is_finite() {
            s.push_str(&format!("{x:.12e}"));
        } else {
            s.push_str(&format!("\"{x}\""));
        }
    }
    s.push(']');
    s
}

/// A JSON number, with non-finite values quoted, for the same reason as
/// [`json_arr`].
pub fn json_num(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.12e}")
    } else {
        format!("\"{x}\"")
    }
}

// ─── Provenance and the STATUS convention ────────────────────────────────────

/// The host this process is running on: `MAC_RUN_HOST` (set by
/// `~/projects/fleet/bin/mac-run`) if present, else the system hostname, else
/// `"unknown"`. Recorded in every case record, because a timing number without a
/// host is not a measurement.
pub fn host_name() -> String {
    if let Ok(h) = std::env::var("MAC_RUN_HOST") {
        if !h.trim().is_empty() {
            return h.trim().to_string();
        }
    }
    // Linux.
    if let Ok(h) = std::fs::read_to_string("/etc/hostname") {
        if !h.trim().is_empty() {
            return h.trim().to_string();
        }
    }
    // macOS has no /etc/hostname.
    if let Ok(out) = std::process::Command::new("hostname").output() {
        let h = String::from_utf8_lossy(&out.stdout).trim().to_string();
        if !h.is_empty() {
            return h;
        }
    }
    "unknown".to_string()
}

/// Print a `STATUS:` line and flush stdout immediately.
///
/// Prefer the [`status!`] macro. The flush is the load-bearing part: a buffered
/// line in a process the fleet kills is a line that never existed, and
/// *"no STATUS line; timed out or crashed"* is this fleet's single most common
/// CFD failure report.
pub fn status_line(body: &str) {
    let mut out = std::io::stdout().lock();
    let _ = writeln!(out, "STATUS: {body}");
    let _ = out.flush();
}

/// `status!("start {case} n={n}")` — a flushed `STATUS:` line.
///
/// Print one **before** the run and one after. The first names the case that was
/// in flight when a log is truncated by a kill; the second reports the
/// [`StopReason`] and the numbers.
#[macro_export]
macro_rules! status {
    ($($arg:tt)*) => {
        $crate::bench::status_line(&::std::format!($($arg)*))
    };
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_run_stopped_by_the_cap_records_its_reason_rather_than_vanishing() {
        // Cap of 0 s is still a *finite* cap; make it small but real so the first
        // check passes and a later one trips.
        let mut g = RunGuard::new(0.05);
        let mut steps = 0u64;
        while g.should_continue() {
            std::thread::sleep(std::time::Duration::from_millis(10));
            steps += 1;
            g.completed_step();
            assert!(steps < 1000, "cap never tripped");
        }
        // It ran (the cap is not a refusal to start) and it stopped with a reason.
        assert!(steps >= 1, "the cap must not pre-empt the very first step");
        assert_eq!(g.stop_reason(), StopReason::WallClockCap);
        assert!(g.stop_reason().is_budget_stop());
        assert!(!g.stop_reason().is_scoreable(), "a capped case must not be scored");
        assert_eq!(g.steps(), steps);
        // And the record round-trips through the wire format.
        assert_eq!(
            StopReason::from_key(g.stop_reason().key()),
            Some(StopReason::WallClockCap)
        );
    }

    #[test]
    fn an_uncapped_guard_reports_reached_and_the_first_reason_latched_wins() {
        let mut g = RunGuard::new(f64::INFINITY);
        assert!(g.should_continue());
        g.completed_step();
        assert_eq!(g.stop_reason(), StopReason::ReachedTOut);
        g.stop_with(StopReason::Positivity);
        g.stop_with(StopReason::WallClockCap); // must not overwrite the physics failure
        assert_eq!(g.stop_reason(), StopReason::Positivity);
        assert!(!g.should_continue());
    }

    #[test]
    fn an_interrupted_write_leaves_either_the_previous_file_or_none() {
        let dir = std::env::temp_dir().join(format!("cfd_bench_atomic_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let name = "case.json";
        let final_path = dir.join(name);
        let tmp = atomic_tmp_path(&dir, name);

        // 1. Nothing written yet: no file at all (not an empty one).
        std::fs::create_dir_all(&dir).unwrap();
        assert!(!final_path.exists());

        // 2. A write that is interrupted after the temp file exists but before the
        //    rename — exactly what a kill mid-write looks like. The published name
        //    is still absent, and the only residue is the dot-prefixed temp file,
        //    which no reader globs for.
        std::fs::write(&tmp, "{\"partial\": ").unwrap();
        assert!(!final_path.exists(), "a pre-rename kill must publish nothing");
        assert!(tmp.file_name().unwrap().to_str().unwrap().starts_with('.'));

        // 3. A completed write publishes the whole body.
        write_atomic(&dir, name, "{\"v\":1}").unwrap();
        assert_eq!(std::fs::read_to_string(&final_path).unwrap(), "{\"v\":1}");

        // 4. A second write that is interrupted pre-rename leaves the PREVIOUS
        //    file intact and complete, never a truncation of it.
        std::fs::write(&tmp, "{\"v\":2, trunc").unwrap();
        assert_eq!(
            std::fs::read_to_string(&final_path).unwrap(),
            "{\"v\":1}",
            "the previous record must survive an interrupted rewrite"
        );

        // 5. And the next completed write replaces it atomically, clearing nothing
        //    behind: the temp name is reused, so no debris accumulates.
        write_atomic(&dir, name, "{\"v\":2}").unwrap();
        assert_eq!(std::fs::read_to_string(&final_path).unwrap(), "{\"v\":2}");
        assert!(!tmp.exists(), "the temp file must not survive a successful write");

        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn non_finite_numbers_stay_parseable_and_visible() {
        assert_eq!(json_arr(&[1.0, -2.5]), "[1.000000000000e0,-2.500000000000e0]");
        let s = json_arr(&[f64::NAN, f64::INFINITY, f64::NEG_INFINITY]);
        assert_eq!(s, "[\"NaN\",\"inf\",\"-inf\"]");
        assert_eq!(json_num(f64::NAN), "\"NaN\"");
        assert_eq!(json_arr(&[]), "[]");
    }

    #[test]
    fn stop_reason_keys_round_trip_and_unknown_keys_are_rejected() {
        for r in [
            StopReason::ReachedTOut,
            StopReason::WallClockCap,
            StopReason::MaxSteps,
            StopReason::Positivity,
        ] {
            assert_eq!(StopReason::from_key(r.key()), Some(r));
        }
        assert_eq!(StopReason::from_key("finished"), None);
        assert_eq!(StopReason::default(), StopReason::ReachedTOut);
    }
}
