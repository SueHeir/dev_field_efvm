//! Crash-safe case runner — the **Rust half** of `examples/_sweeplib/`.
//!
//! This module exists to kill one specific failure mode. Between 2026-12-04 and
//! 2026-12-05 thirteen `cfd` goals in this repo died with
//!
//! ```text
//! no STATUS line; timed out or crashed
//! ```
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
//! 2. **A hard per-case wall clock that is recorded, not just enforced.**
//!    [`WallCap`] is polled from the time loop; a case that trips it stops where
//!    it is and reports [`Stop::WallClock`].
//! 3. **WITHHELD, never PASS.** [`verdict`] is the single place that decides a
//!    case's label, and it **cannot** return `PASS` for a case that did not run
//!    to completion. A capped case is `WITHHELD`, so it can never be quoted as a
//!    result. A breach of the band is still a `FAIL` whether or not the budget
//!    finished.
//! 4. **Per-case JSON written atomically the instant the case finishes.**
//!    [`write_case_json`] writes a unique same-directory temp file and
//!    `rename(2)`s it into place.
//! 5. **Provenance on every record.** [`host`], [`target`], and [`arch_string`]
//!    stamp the machine into the JSON, and [`timing`] turns a `(steps, wall,
//!    cells)` triple into `us_per_step` / `us_per_cell_step`.
//!
//! Deliberately NOT here: anything that decides a band, a physical constant, or
//! what a case measures. This module cannot change a result; it can only decide
//! whether a result survives and what it is allowed to be called.

use std::time::Instant;

fn cap_exceeded(elapsed_s: f64, cap_s: f64) -> bool {
    cap_s > 0.0 && cap_s.is_finite() && elapsed_s > cap_s
}

// ─── Argument parsing ───────────────────────────────────────────────────────

/// `--name value` from the process argv, or `default`.
///
/// Positional, order-independent, and unknown flags are ignored. If a flag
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
/// `/etc/hostname` covers the local `qsub` path, `hostname` covers macOS, and
/// `"local"` covers none being available.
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
        .or_else(|| {
            std::process::Command::new("hostname")
                .output()
                .ok()
                .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
                .filter(|s| !s.is_empty())
        })
        .unwrap_or_else(|| "local".to_string())
}

/// Canonical `ARCH-OS` string (e.g. `aarch64-macos`, `x86_64-linux`).
pub fn arch_string() -> String {
    format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS)
}

/// The target triple-ish string for this case.
///
/// `CFD_SWEEP_TARGET` is what `sweeplib.py` exports (`<uname -m>-<uname -s>`);
/// `CARB_TARGET` is the name `bench_carbuncle`'s own driver used before this
/// module existed and is still honoured so a JSON written by either driver
/// reads the same. Falling back to [`arch_string`] means the field is never empty.
pub fn target() -> String {
    for key in ["CFD_SWEEP_TARGET", "CARB_TARGET"] {
        if let Ok(v) = std::env::var(key) {
            if !v.trim().is_empty() {
                return v;
            }
        }
    }
    arch_string()
}

// ─── JSON helpers ───────────────────────────────────────────────────────────

/// Format a slice of `f64` as a compact JSON array with `{:.12e}` precision.
/// Non-finite values are emitted as `null` so the output remains valid JSON.
pub fn jarr(xs: &[f64]) -> String {
    let mut s = String::with_capacity(xs.len() * 20 + 2);
    s.push('[');
    for (i, x) in xs.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        if x.is_finite() {
            s.push_str(&format!("{x:.12e}"));
        } else {
            s.push_str("null");
        }
    }
    s.push(']');
    s
}

// ─── The hard per-case wall clock ───────────────────────────────────────────

/// A hard per-case wall-clock cap, polled from the time loop.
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
        cap_exceeded(elapsed_s, limit_s)
            || (limit_s > 0.0 && limit_s.is_finite() && elapsed_s == limit_s)
    }

    /// Poll from the time loop. Returns `Some(Stop::WallClock)` and prints the
    /// reason once the cap is reached.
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

/// Why a case's time loop stopped. Written into every case JSON.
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

/// Classify a case:
/// * `breached` -> `FAIL`, finished or not.
/// * otherwise, `stop.is_complete()` -> `PASS`.
/// * otherwise -> `WITHHELD`.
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

/// Print the case identity **before** any compute and flush stdout.
pub fn status_start(case_id: &str, detail: &str) {
    println!("STATUS: start {case_id} {detail} host={}", host());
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
#[derive(Clone, Copy, Debug)]
pub struct Timing {
    pub wall_seconds: f64,
    pub steps: u64,
    pub cells: u64,
    pub us_per_step: f64,
    pub us_per_cell_step: f64,
}

/// Build the timing figures. Guards against a zero step/cell count.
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

/// Write a case record atomically (unique same-directory temp file + `sync_all` + `rename`).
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
    use super::*;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::thread;
    use std::time::{Duration, SystemTime, UNIX_EPOCH};

    static TEMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

    struct UniqueTempDir {
        path: PathBuf,
    }

    impl UniqueTempDir {
        fn new(label: &str) -> Self {
            let nanos = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0);
            let seq = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
            let dir_name = format!(
                "case_runner_tests_{}_{}_{}_{}",
                label,
                std::process::id(),
                nanos,
                seq
            );
            let path = std::env::temp_dir().join(dir_name);
            fs::create_dir_all(&path).expect("failed to create unique temp dir");
            Self { path }
        }

        fn path(&self) -> &Path {
            &self.path
        }
    }

    impl Drop for UniqueTempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.path);
        }
    }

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

    #[test]
    fn verdict_completion_without_breach_is_pass() {
        assert_eq!(verdict(false, Stop::Complete), PASS);
        assert!(Stop::Complete.is_complete());
        assert_eq!(Stop::Complete.key(), "steps_complete");
    }

    #[test]
    fn verdict_timeout_without_breach_is_withheld_never_pass() {
        assert_eq!(verdict(false, Stop::WallClock), WITHHELD);
        assert_ne!(verdict(false, Stop::WallClock), PASS);
        assert!(!Stop::WallClock.is_complete());
        assert_eq!(Stop::WallClock.key(), "wall_clock");
    }

    #[test]
    fn verdict_nonphysical_without_breach_is_withheld() {
        assert_eq!(verdict(false, Stop::Nonphysical), WITHHELD);
        assert!(!Stop::Nonphysical.is_complete());
        assert_eq!(Stop::Nonphysical.key(), "nonphysical");
    }

    #[test]
    fn verdict_breach_is_always_fail_regardless_of_stop_reason() {
        assert_eq!(verdict(true, Stop::Complete), FAIL);
        assert_eq!(verdict(true, Stop::WallClock), FAIL);
        assert_eq!(verdict(true, Stop::Nonphysical), FAIL);
    }

    #[test]
    fn wall_cap_disabled_when_limit_non_positive() {
        let zero_cap = WallCap::start(0.0);
        assert_eq!(zero_cap.limit(), 0.0);
        assert!(!zero_cap.expired());
        assert_eq!(zero_cap.trip(10, 100), None);

        let neg_cap = WallCap::start(-1.0);
        assert_eq!(neg_cap.limit(), -1.0);
        assert!(!neg_cap.expired());
        assert_eq!(neg_cap.trip(10, 100), None);
    }

    #[test]
    fn wall_cap_trips_after_expiry_and_produces_withheld_or_fail_verdict() {
        let long_cap = WallCap::start(60.0);
        assert_eq!(long_cap.limit(), 60.0);
        assert!(long_cap.elapsed() >= 0.0);
        assert!(!long_cap.expired());
        assert_eq!(long_cap.trip(1, 100), None);

        let short_cap = WallCap::start(0.001);
        thread::sleep(Duration::from_millis(10));
        assert!(short_cap.expired());
        let stop = short_cap
            .trip(42, 100)
            .expect("expired WallCap must return Stop::WallClock");
        assert_eq!(stop, Stop::WallClock);
        assert_eq!(verdict(false, stop), WITHHELD);
        assert_eq!(verdict(true, stop), FAIL);
    }

    #[test]
    fn write_case_json_creates_nested_dirs_and_leaves_no_tmp_file() {
        let tmp = UniqueTempDir::new("create");
        let target_path = tmp.path().join("nested").join("dir").join("case_a.json");
        let target_str = target_path
            .to_str()
            .expect("temp path should be valid UTF-8");
        let body = "{\n  \"case\": \"a\",\n  \"verdict\": \"PASS\"\n}\n";

        let written = write_case_json(target_str, body);
        assert_eq!(written, target_path);

        let on_disk = fs::read_to_string(&target_path).expect("written JSON should be readable");
        assert_eq!(on_disk, body);

        let dot_tmp = target_path
            .parent()
            .expect("target has parent")
            .join(".case_a.json.tmp");
        assert!(!dot_tmp.exists(), "temporary dotfile must be renamed away");
    }

    #[test]
    fn write_case_json_replaces_prior_json_record_cleanly() {
        let tmp = UniqueTempDir::new("replace");
        let target_path = tmp.path().join("case_b.json");
        let target_str = target_path
            .to_str()
            .expect("temp path should be valid UTF-8");

        let prior_body = "{\n  \"case\": \"b\",\n  \"verdict\": \"WITHHELD\",\n  \"stop_reason\": \"wall_clock\",\n  \"note\": \"longer prior record that must not leave trailing bytes\"\n}\n";
        let replacement_body = "{\n  \"case\": \"b\",\n  \"verdict\": \"PASS\",\n  \"stop_reason\": \"steps_complete\"\n}\n";

        let first = write_case_json(target_str, prior_body);
        assert_eq!(first, target_path);
        assert_eq!(
            fs::read_to_string(&target_path).expect("prior JSON should be readable"),
            prior_body
        );

        let second = write_case_json(target_str, replacement_body);
        assert_eq!(second, target_path);
        assert_eq!(
            fs::read_to_string(&target_path).expect("replacement JSON should be readable"),
            replacement_body
        );
    }

    #[test]
    fn timing_computes_rates_and_guards_zero_denominators() {
        let t = timing(2.0, 1000, 500);
        assert!((t.us_per_step - 2000.0).abs() < 1e-9);
        assert!((t.us_per_cell_step - 4.0).abs() < 1e-9);

        let fields = t.json_fields();
        assert!(fields.contains("\"wall_seconds\": 2.000,"));
        assert!(fields.contains("\"steps_done\": 1000,"));
        assert!(fields.contains("\"cells\": 500,"));
        assert!(fields.contains("\"us_per_step\": 2000.0000,"));
        assert!(fields.contains("\"us_per_cell_step\": 4.000000,"));

        let zero_steps = timing(1.5, 0, 100);
        assert_eq!(zero_steps.us_per_step, 0.0);
        assert_eq!(zero_steps.us_per_cell_step, 0.0);
        assert!(zero_steps.us_per_step.is_finite());
        assert!(zero_steps.us_per_cell_step.is_finite());

        let zero_cells = timing(1.5, 10, 0);
        assert!((zero_cells.us_per_step - 150000.0).abs() < 1e-9);
        assert_eq!(zero_cells.us_per_cell_step, 0.0);
        assert!(zero_cells.us_per_cell_step.is_finite());
    }

    #[test]
    fn provenance_and_jarr_helpers_work() {
        assert!(!host().trim().is_empty());
        assert!(!target().trim().is_empty());
        assert!(!arch_string().trim().is_empty());
        assert_eq!(jarr(&[]), "[]");
        assert_eq!(
            jarr(&[1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY]),
            "[1.000000000000e0,null,null,null]"
        );
    }
}
