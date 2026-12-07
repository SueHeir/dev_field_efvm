//! Standalone regression tests for `examples/_sweeplib/case_runner.rs`.
//!
//! Run directly with:
//! `rustc --test examples/_sweeplib/case_runner_tests.rs`

#[path = "case_runner.rs"]
mod case_runner;

use case_runner::{
    host, target, timing, verdict, write_case_json, Stop, WallCap, FAIL, PASS, WITHHELD,
};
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

    let dot_tmp = tmp.path().join(".case_b.json.tmp");
    assert!(
        !dot_tmp.exists(),
        "temporary dotfile must not remain after replacement"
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
fn provenance_helpers_return_non_empty_strings() {
    assert!(!host().trim().is_empty());
    assert!(!target().trim().is_empty());
}
