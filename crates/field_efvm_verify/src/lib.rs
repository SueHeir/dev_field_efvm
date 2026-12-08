//! Did the gate pass, and may it say so?
//!
//! `field_efvm_verify` is the CFD tier's **verification result sink**. A gate feeds it
//! rows; it prints them, writes one
//! `gate,case,metric,value,band,status` CSV, and returns the single boolean the
//! binary turns into an exit code.
//!
//! It exists as its own crate because the sink is the part of a verification
//! gate that decides the verdict, and a verdict-maker that can only be
//! exercised by running a 1000-step CFD simulation is a verdict-maker nobody
//! tests. Nothing in here depends on a mesh, a solver, MPI or an `App`, so the
//! rules below are unit-tested directly — see the test module at the bottom of
//! this file. (Same reasoning as `field_efvm_diag`, whose locators take slices for the
//! same reason.)
//!
//! # The three row kinds, and why there are three
//!
//! Harvested from `examples/bench_verification`, where the distinction was
//! discovered the hard way. Together they are the mechanism that stops a
//! diagnostic from quietly becoming a gate nobody derived a band for, and stops
//! a gate from passing on no data at all.
//!
//! | method | band | can FAIL | for |
//! |---|---|---|---|
//! | [`Results::check`]   | yes | yes | a quantity with a **pre-derived** pass band: `value <= band` |
//! | [`Results::note`]    | no  | **no** | a number worth recording that is *not* a conservation statement — wall momentum impulse, refinement-face counts, final time |
//! | [`Results::require`] | no  | yes | a **non-vacuity precondition**: "this run really did straddle a refinement jump", "the blob really is inside the box", "the step loop really ran 1000 steps" |
//!
//! * `note` is the escape hatch that keeps `check` honest. A diagnostic with no
//!   derived band must not be gated — but it must still be *recorded*, or the
//!   next person re-derives it from scratch. `note` rows carry the literal
//!   status `DIAGNOSTIC` and are structurally incapable of failing a gate.
//! * `require` is the escape hatch that keeps `check` *sharp*. Almost every
//!   verification identity here is trivially satisfied by a run that did
//!   nothing: a uniform state conserves perfectly, an unrefined mesh has no
//!   refinement jump to get wrong, a single-rank run has no cross-rank seam. A
//!   `require` row has no band because there is no tolerance to state — the
//!   precondition either held or the measurement is worthless.
//!
//! # The vacuity rule
//!
//! [`Results::verdict`] is `checks > 0 && failed == 0`. The `checks > 0` half is
//! load-bearing and is the reason this crate exists at the altitude it does: a
//! gate that emitted only `note` rows has measured nothing, and "nothing
//! failed" is not the same claim as "something passed". Without that clause a
//! gate whose `check`/`require` calls were all skipped — an early `return`, a
//! `cfg` that compiled them out, a loop over an empty case list — would exit 0
//! and read as green in CI.
//!
//! # Usage
//!
//! ```
//! use field_efvm_verify::Results;
//!
//! let mut res = Results::new("my_gate");
//! res.require("case-a", "steps_completed", 1000 == 1000, 1000.0);
//! res.note("case-a", "final_time", 1.25e-3);
//! res.check("case-a", "max_rel_drift", 4.2e-15, 1e-12);
//! assert!(res.verdict());
//!
//! // Scratch directory, scoped by pid: two `cargo test` runs on one box (two
//! // feature sets, two worktrees) share `temp_dir()`, and a fixed name would
//! // let one run's cleanup delete the other's evidence mid-assert.
//! let out = std::env::temp_dir().join(format!("cfd_verify_doctest_{}", std::process::id()));
//! assert!(res.finish(&out));
//! assert!(out.join("my_gate.csv").exists());
//! # std::fs::remove_dir_all(&out).unwrap();
//! ```

pub mod case_runner;

use std::path::Path;

/// The CSV header every gate's results file carries.
pub const CSV_HEADER: &str = "gate,case,metric,value,band,status";

/// Status string of an ungated [`Results::note`] row.
pub const STATUS_DIAGNOSTIC: &str = "DIAGNOSTIC";

/// Collects `gate,case,metric,value,band,status` rows and reports overall pass.
///
/// Rows are kept in insertion order, which is the order they were printed, so
/// the CSV and the console transcript of a run are the same document.
pub struct Results {
    gate: &'static str,
    rows: Vec<String>,
    failed: usize,
    checks: usize,
}

impl Results {
    /// A fresh sink for gate `gate`. The name becomes the first CSV column and
    /// the `<gate>.csv` file stem.
    pub fn new(gate: &'static str) -> Self {
        Self {
            gate,
            rows: Vec::new(),
            failed: 0,
            checks: 0,
        }
    }

    /// The gate's name.
    pub fn gate(&self) -> &'static str {
        self.gate
    }

    /// A gated row: `value <= band` is the PASS condition.
    ///
    /// A non-finite `value` is always a FAIL — `NaN <= band` is `false` in IEEE
    /// 754 anyway, but the explicit `is_finite` also rejects `-inf`, which would
    /// otherwise sail under any band.
    pub fn check(&mut self, case: &str, metric: &str, value: f64, band: f64) -> bool {
        let pass = value.is_finite() && value <= band;
        self.checks += 1;
        if !pass {
            self.failed += 1;
        }
        println!(
            "  {:<34} {:<22} {:>12.4e}  <= {:>8.1e}   {}",
            case,
            metric,
            value,
            band,
            if pass { "PASS" } else { "FAIL" },
        );
        self.rows.push(format!(
            "{},{},{},{:.17e},{:.17e},{}",
            self.gate,
            case,
            metric,
            value,
            band,
            if pass { "PASS" } else { "FAIL" }
        ));
        pass
    }

    /// An ungated row: recorded and printed, never a FAIL. Used for the
    /// diagnostics that are *not* conservation statements (wall momentum
    /// impulse, refinement-face counts, …) so they cannot silently become a
    /// gate nobody derived a band for.
    pub fn note(&mut self, case: &str, metric: &str, value: f64) {
        println!(
            "  {:<34} {:<22} {:>12.4e}  (diagnostic)",
            case, metric, value
        );
        self.rows.push(format!(
            "{},{},{},{:.17e},,{}",
            self.gate, case, metric, value, STATUS_DIAGNOSTIC
        ));
    }

    /// Fail the gate outright with no numeric band — used for non-vacuity
    /// preconditions ("this run really did straddle a refinement jump").
    ///
    /// `detail` is the number that *motivated* the verdict (the face count, the
    /// step count, the density spread) and is recorded in the `value` column so
    /// a FAIL is diagnosable from the CSV alone. It is never compared against
    /// anything: `ok` is the whole decision, which is why this is not a
    /// `check` with a band of zero.
    pub fn require(&mut self, case: &str, metric: &str, ok: bool, detail: f64) -> bool {
        self.checks += 1;
        if !ok {
            self.failed += 1;
        }
        println!(
            "  {:<34} {:<22} {:>12.4e}  precondition  {}",
            case,
            metric,
            detail,
            if ok { "PASS" } else { "FAIL" }
        );
        self.rows.push(format!(
            "{},{},{},{:.17e},,{}",
            self.gate,
            case,
            metric,
            detail,
            if ok { "PASS" } else { "FAIL" }
        ));
        ok
    }

    /// How many gated rows (`check` + `require`) have been recorded.
    pub fn checks(&self) -> usize {
        self.checks
    }

    /// How many gated rows failed.
    pub fn failed(&self) -> usize {
        self.failed
    }

    /// The rows in insertion order, without the header.
    pub fn rows(&self) -> &[String] {
        &self.rows
    }

    /// The gate's verdict: **at least one** gated row, and none of them failed.
    ///
    /// See "The vacuity rule" in the crate docs for why the first clause is not
    /// optional. [`Results::finish`] returns exactly this.
    pub fn verdict(&self) -> bool {
        self.checks > 0 && self.failed == 0
    }

    /// The full CSV text, header included.
    pub fn csv(&self) -> String {
        let mut text = String::from(CSV_HEADER);
        text.push('\n');
        for r in &self.rows {
            text.push_str(r);
            text.push('\n');
        }
        text
    }

    /// Write `<out>/<gate>.csv`, print the summary line, and return the verdict.
    ///
    /// Panics if the directory cannot be created or the file cannot be written:
    /// a verification gate that silently loses its evidence is worse than one
    /// that aborts.
    pub fn finish(self, out: &Path) -> bool {
        std::fs::create_dir_all(out).expect("create results dir");
        let path = out.join(format!("{}.csv", self.gate));
        std::fs::write(&path, self.csv()).expect("write results csv");
        let verdict = self.verdict();
        println!(
            "\n{}: {}/{} checks passed  -> {}",
            self.gate,
            self.checks - self.failed,
            self.checks,
            if verdict { "PASS" } else { "FAIL" }
        );
        if self.checks == 0 {
            println!("  (no gated rows: this gate measured nothing, which is a FAIL, not a pass)");
        }
        println!("wrote {}", path.display());
        verdict
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    /// A private scratch directory. `CARGO_TARGET_TMPDIR` is not set for unit
    /// tests (only for integration tests and benches), so derive one from the
    /// process id instead; the pid keeps concurrent `cargo test` runs apart.
    fn tmp(name: &str) -> PathBuf {
        let p = std::env::temp_dir().join(format!("cfd_verify_{}_{}", std::process::id(), name));
        let _ = std::fs::remove_dir_all(&p);
        p
    }

    /// Fields of one CSV row.
    fn fields(row: &str) -> Vec<&str> {
        row.split(',').collect()
    }

    // ── The vacuity rules: the point of the whole crate ──────────────────────

    /// **A `require` row with no data FAILS rather than passing vacuously.**
    ///
    /// This is the exact shape of `freestream_amr`'s `coarse_fine_faces`
    /// precondition on a mesh that turned out to carry no refinement jump: the
    /// measurement came back zero, so there was nothing to get wrong, so the
    /// drift `check` that follows proves nothing. A sink that let that through
    /// would report PASS on a gate that tested nothing.
    #[test]
    fn require_row_with_no_data_fails_rather_than_passing_vacuously() {
        let mut res = Results::new("freestream_amr");
        let coarse_fine_faces = 0.0; // the measurement: the mesh had no jump
        let ok = res.require(
            "hllc/slab",
            "coarse_fine_faces",
            coarse_fine_faces > 0.0,
            coarse_fine_faces,
        );
        // The drift check itself passes perfectly — on a mesh with nothing to test.
        res.check("hllc/slab", "max_rel_drift", 0.0, 1e-12);

        assert!(!ok, "require must report the precondition as unmet");
        assert_eq!(res.failed(), 1);
        assert_eq!(res.checks(), 2);
        assert!(
            !res.verdict(),
            "a gate whose non-vacuity precondition failed must not PASS, however \
             clean its gated numbers are"
        );
        let f = fields(&res.rows()[0]);
        assert_eq!(f[2], "coarse_fine_faces");
        assert_eq!(f[4], "", "a require row has no band");
        assert_eq!(f[5], "FAIL");
    }

    /// A gate that emitted only `note` rows has measured nothing, and "nothing
    /// failed" is not "something passed".
    #[test]
    fn gate_with_no_gated_rows_is_not_a_pass() {
        let mut res = Results::new("all_diagnostics");
        res.note("case", "final_time", 1.0);
        res.note("case", "cells_total", 4096.0);
        assert_eq!(res.failed(), 0);
        assert_eq!(res.checks(), 0);
        assert!(!res.verdict(), "0/0 checks passed is not a PASS");
    }

    /// The same, through `finish`, which is what the binary's exit code reads.
    #[test]
    fn finish_on_an_empty_gate_returns_false_and_still_writes_the_csv() {
        let out = tmp("empty_gate");
        let res = Results::new("empty");
        assert!(!res.finish(&out));
        let text = std::fs::read_to_string(out.join("empty.csv")).unwrap();
        assert_eq!(text, format!("{CSV_HEADER}\n"));
    }

    /// A met precondition is a pass and contributes a passing gated row, so a
    /// gate made only of `require`s is a real gate.
    #[test]
    fn require_that_holds_passes_and_counts_as_a_check() {
        let mut res = Results::new("g");
        assert!(res.require("c", "steps_completed", true, 1000.0));
        assert_eq!((res.checks(), res.failed()), (1, 0));
        assert!(res.verdict());
        assert_eq!(fields(&res.rows()[0])[5], "PASS");
    }

    // ── `note` can never fail a gate ─────────────────────────────────────────

    #[test]
    fn note_never_fails_a_gate_whatever_the_value() {
        let mut res = Results::new("conservation");
        res.check("hllc/slipwall", "mass", 1e-15, 1e-11);
        // Wall momentum impulse: a real, large, physically correct number that
        // is not a conservation statement. Even NaN or infinity must not gate.
        res.note("hllc/slipwall", "momentum_x", 3.7e-2);
        res.note("hllc/slipwall", "momentum_y", f64::NAN);
        res.note("hllc/slipwall", "momentum_z", f64::INFINITY);
        assert_eq!((res.checks(), res.failed()), (1, 0));
        assert!(res.verdict());
        for row in &res.rows()[1..] {
            let f = fields(row);
            assert_eq!(f[4], "", "a note row has no band");
            assert_eq!(f[5], STATUS_DIAGNOSTIC);
        }
    }

    // ── `check` semantics ────────────────────────────────────────────────────

    #[test]
    fn check_passes_at_the_band_and_fails_just_above_it() {
        let mut res = Results::new("g");
        assert!(res.check("c", "m", 1e-12, 1e-12), "value == band is a PASS");
        assert!(
            !res.check("c", "m", 1.0000000000000002e-12, 1e-12),
            "one ulp above the band is a FAIL"
        );
        assert_eq!((res.checks(), res.failed()), (2, 1));
        assert!(!res.verdict());
    }

    /// A gate whose metric went non-finite has lost its meaning; `NaN <= band`
    /// is already false, but `-inf <= band` is *true* and must still FAIL.
    #[test]
    fn non_finite_values_fail_including_negative_infinity() {
        let mut res = Results::new("g");
        assert!(!res.check("c", "nan", f64::NAN, 1e-11));
        assert!(!res.check("c", "pinf", f64::INFINITY, 1e-11));
        assert!(
            !res.check("c", "ninf", f64::NEG_INFINITY, 1e-11),
            "-inf satisfies `<= band` and would otherwise pass"
        );
        assert_eq!((res.checks(), res.failed()), (3, 3));
    }

    /// The negative-control idiom `bench_verification` uses: `check` returns the
    /// row verdict so a gate can assert the band was *tripped*.
    #[test]
    fn check_returns_the_row_verdict_for_negative_controls() {
        let mut res = Results::new("conservation_negative_control");
        let band_tripped = !res.check("hllc/slipwall+leak", "mass", 1e-10, 1e-11);
        assert!(band_tripped);
        assert!(!res.verdict(), "the sink's own verdict is still FAIL");
    }

    // ── CSV shape ────────────────────────────────────────────────────────────

    #[test]
    fn csv_has_the_documented_header_and_six_columns_per_row() {
        let mut res = Results::new("mygate");
        res.check("case/a", "max_rel_drift", 2.5e-15, 1e-12);
        res.note("case/a", "final_time", 0.25);
        res.require("case/a", "steps_completed", true, 1000.0);
        let text = res.csv();
        let lines: Vec<&str> = text.trim_end().split('\n').collect();
        assert_eq!(lines[0], CSV_HEADER);
        assert_eq!(lines.len(), 4);
        for line in &lines[1..] {
            let f = fields(line);
            assert_eq!(f.len(), 6, "row {line:?} is not six columns");
            assert_eq!(f[0], "mygate");
            assert_eq!(f[1], "case/a");
        }
        // Full f64 precision, so a reader can reproduce the comparison exactly.
        assert_eq!(fields(lines[1])[3], "2.50000000000000000e-15");
        assert_eq!(fields(lines[1])[4], "9.99999999999999980e-13");
    }

    #[test]
    fn finish_writes_the_csv_named_after_the_gate() {
        let out = tmp("named_gate");
        let mut res = Results::new("freestream_uniform");
        res.check("hllc/periodic", "max_rel_drift", 1e-16, 1e-12);
        let expected = res.csv();
        assert!(res.finish(&out));
        let text = std::fs::read_to_string(out.join("freestream_uniform.csv")).unwrap();
        assert_eq!(text, expected);
    }

    #[test]
    fn rows_keep_insertion_order() {
        let mut res = Results::new("g");
        res.require("c", "first", true, 0.0);
        res.note("c", "second", 0.0);
        res.check("c", "third", 0.0, 1.0);
        let metrics: Vec<&str> = res.rows().iter().map(|r| fields(r)[2]).collect();
        assert_eq!(metrics, ["first", "second", "third"]);
    }
}
