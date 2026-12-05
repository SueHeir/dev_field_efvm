//! Did the gate pass, and may it say so?
//!
//! `cfd_verify` is the CFD tier's **verification result sink**. A gate feeds it
//! rows; it prints them, writes one
//! `gate,case,metric,value,band,status` CSV, and returns the single boolean the
//! binary turns into an exit code.
//!
//! It exists as its own crate because the sink is the part of a verification
//! gate that decides the verdict, and a verdict-maker that can only be
//! exercised by running a 1000-step CFD simulation is a verdict-maker nobody
//! tests. Nothing in here depends on a mesh, a solver, MPI or an `App`, so the
//! rules below are unit-tested directly — see the test module at the bottom of
//! this file. (Same reasoning as `cfd_diag`, whose locators take slices for the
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
//! # The declared-case rule
//!
//! `checks > 0` is a floor, not a coverage check, and that gap was this crate's
//! stated weakness: the sink could not tell a gate that ran its whole
//! scheme-by-BC matrix from one that silently lost half of it. A build that
//! skipped a feature, a case that `return`ed early, a loop whose bound came
//! from a config that changed — any of those leaves every surviving row passing
//! and prints PASS over a plausible-looking CSV.
//!
//! [`Results::expect_cases`] closes it. A gate names its cases up front;
//! [`Results::finish`] fails if a declared case gated nothing, **naming it**,
//! and fails symmetrically if a case reported rows without being declared.
//! Declaring nothing keeps the old behaviour exactly, so no existing caller
//! changes meaning.
//!
//! ```
//! use cfd_verify::Results;
//! let mut res = Results::new("conservation").expect_cases(&["hllc/slipwall", "hllc/periodic"]);
//! res.check("hllc/slipwall", "mass", 1e-15, 1e-11);
//! // the periodic half of the matrix never ran
//! assert!(!res.verdict());
//! assert_eq!(res.missing_cases(), ["hllc/periodic"]);
//! ```
//!
//! # Usage
//!
//! ```
//! use cfd_verify::Results;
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

use std::path::Path;

/// The CSV header every gate's results file carries.
pub const CSV_HEADER: &str = "gate,case,metric,value,band,status";

/// Status string of an ungated [`Results::note`] row.
pub const STATUS_DIAGNOSTIC: &str = "DIAGNOSTIC";

/// Case name of the single gate-level coverage row [`Results::expect_cases`]
/// adds at [`Results::finish`].
///
/// Parenthesised so it cannot collide with a real case name — a case name in
/// this repo is a `scheme/bc` or `npN` slug — and so it is exempt from the
/// undeclared-case check it is itself reporting.
pub const CASE_COVERAGE: &str = "(declared-cases)";

/// Metric of the gate-level coverage row: PASS iff every declared case
/// reported at least one gated row and no undeclared case reported any row.
/// Its `value` column is the number of declared cases.
pub const METRIC_COVERAGE: &str = "declared_cases_present";

/// Metric of a row naming a **declared** case that produced no gated row. Its
/// `value` column is how many rows of *any* kind that case did produce, so `0`
/// ("the case never ran at all") is distinguishable from `3` ("the case ran but
/// only got as far as its diagnostics").
pub const METRIC_CASE_MISSING: &str = "case_missing";

/// Metric of a row naming a case that reported rows but was never declared.
/// Its `value` column is how many rows it reported.
pub const METRIC_CASE_UNDECLARED: &str = "case_undeclared";

/// Collects `gate,case,metric,value,band,status` rows and reports overall pass.
///
/// Rows are kept in insertion order, which is the order they were printed, so
/// the CSV and the console transcript of a run are the same document.
pub struct Results {
    gate: &'static str,
    rows: Vec<String>,
    failed: usize,
    checks: usize,
    /// The case names this gate said it would measure, in declaration order,
    /// deduplicated. Empty means "this gate declares nothing", which is
    /// exactly today's behaviour: no coverage row, no coverage verdict.
    declared: Vec<String>,
    /// Per case name, in first-seen order: `(name, rows_of_any_kind,
    /// gated_rows)`. This is the record that lets `finish` say which declared
    /// case never arrived, and which arrived without being declared.
    seen: Vec<CaseRows>,
}

/// How many rows one case name contributed, and how many of them were gated.
struct CaseRows {
    case: String,
    rows: usize,
    gated: usize,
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
            declared: Vec::new(),
            seen: Vec::new(),
        }
    }

    /// Declare, up front, the exact set of cases this gate intends to measure.
    ///
    /// This closes the hole `checks > 0` leaves open. `checks > 0` proves the
    /// gate measured *something*; it says nothing about whether the gate
    /// measured what it said it would. A gate whose scheme-by-BC-by-resolution
    /// matrix silently lost half its cases — a build that skipped a feature, a
    /// case that `return`ed early, a loop whose bound came from a config that
    /// changed — still prints PASS today, with a plausible-looking CSV, because
    /// the rows that *did* arrive all passed.
    ///
    /// [`Results::finish`] enforces the declaration both ways:
    ///
    /// * a declared case that produced **no gated row** is a FAIL, named in the
    ///   transcript and carried in the CSV as a
    ///   `<case>,`[`METRIC_CASE_MISSING`] row;
    /// * a case that produced rows but was **never declared** is a FAIL too,
    ///   as a `<case>,`[`METRIC_CASE_UNDECLARED`] row. The symmetric half
    ///   matters because it is what catches a renamed or mistyped case: without
    ///   it, `format!("{}/{}", scheme.name(), bc)` changing under the gate's
    ///   feet would read as a *missing* case and a *new* case, and only one of
    ///   those two is loud.
    ///
    /// On success exactly one extra gated row is added — the gate-level
    /// [`CASE_COVERAGE`] / [`METRIC_COVERAGE`] row, whose `value` is the number
    /// of declared cases. That row is the evidence in the CSV that the coverage
    /// rule ran at all; a coverage check that leaves no trace when it passes is
    /// the same kind of unprovable claim this crate exists to refuse.
    ///
    /// A **declared** case needs a gated row, not merely a row: a case that got
    /// as far as its `note`s and then returned before its `check` is precisely
    /// the early-exit this is for. An **undeclared** case is flagged on any row
    /// at all, including a `note` — if a gate writes rows under a case name, it
    /// should be willing to name it.
    ///
    /// Declaring nothing keeps the old behaviour byte for byte: no coverage
    /// row, no coverage clause in [`Results::verdict`].
    ///
    /// ```
    /// use cfd_verify::Results;
    /// let mut res = Results::new("g").expect_cases(&["hllc/periodic", "rusanov/periodic"]);
    /// res.check("hllc/periodic", "drift", 0.0, 1e-12);
    /// // rusanov/periodic never ran:
    /// assert!(!res.verdict());
    /// assert_eq!(res.missing_cases(), ["rusanov/periodic"]);
    /// ```
    #[must_use]
    pub fn expect_cases<S: AsRef<str>>(mut self, cases: &[S]) -> Self {
        for c in cases {
            let c = c.as_ref();
            assert!(
                c != CASE_COVERAGE,
                "`{CASE_COVERAGE}` is reserved for the gate-level coverage row"
            );
            if !self.declared.iter().any(|d| d == c) {
                self.declared.push(c.to_string());
            }
        }
        self
    }

    /// The declared case names, in declaration order. Empty if the gate
    /// declared none.
    pub fn declared_cases(&self) -> &[String] {
        &self.declared
    }

    /// Declared cases that have produced no **gated** row yet, in declaration
    /// order. Always empty if the gate declared nothing.
    pub fn missing_cases(&self) -> Vec<&str> {
        self.declared
            .iter()
            .filter(|d| !self.seen.iter().any(|s| &s.case == *d && s.gated > 0))
            .map(|d| d.as_str())
            .collect()
    }

    /// Cases that produced rows without being declared, in first-seen order.
    /// Always empty if the gate declared nothing.
    pub fn undeclared_cases(&self) -> Vec<&str> {
        if self.declared.is_empty() {
            return Vec::new();
        }
        self.seen
            .iter()
            .filter(|s| !self.declared.iter().any(|d| d == &s.case))
            .map(|s| s.case.as_str())
            .collect()
    }

    /// Record that `case` contributed a row. `gated` distinguishes
    /// `check`/`require` from `note`.
    fn record_case(&mut self, case: &str, gated: bool) {
        if let Some(e) = self.seen.iter_mut().find(|e| e.case == case) {
            e.rows += 1;
            e.gated += usize::from(gated);
        } else {
            self.seen.push(CaseRows {
                case: case.to_string(),
                rows: 1,
                gated: usize::from(gated),
            });
        }
    }

    /// Rows of any kind recorded under `case`.
    fn rows_for(&self, case: &str) -> usize {
        self.seen
            .iter()
            .find(|e| e.case == case)
            .map_or(0, |e| e.rows)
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
        self.record_case(case, true);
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
        self.record_case(case, false);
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
        self.record_case(case, true);
        self.require_raw(case, metric, ok, detail)
    }

    /// [`Results::require`] without the case bookkeeping. Used only by the
    /// coverage enforcement in [`Results::finish`], whose own rows must not
    /// feed back into the sets it has just computed.
    fn require_raw(&mut self, case: &str, metric: &str, ok: bool, detail: f64) -> bool {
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

    /// The gate's verdict: **at least one** gated row, none of them failed, and
    /// — if the gate declared its cases — every declared case gated something
    /// and nothing undeclared reported anything.
    ///
    /// See "The vacuity rule" in the crate docs for why the first clause is not
    /// optional, and [`Results::expect_cases`] for why `checks > 0` alone is
    /// not enough. [`Results::finish`] returns exactly this, which is why the
    /// coverage clause is here and not only inside `finish`: the two must never
    /// be able to disagree.
    ///
    /// A gate that declared no cases gets exactly the old two clauses.
    pub fn verdict(&self) -> bool {
        self.checks > 0
            && self.failed == 0
            && self.missing_cases().is_empty()
            && self.undeclared_cases().is_empty()
    }

    /// Write the declared-case coverage rows, if this gate declared any cases.
    ///
    /// Called once, at the top of [`Results::finish`], so the rows land after
    /// every measurement row and the transcript reads in the order the run
    /// happened. Adds exactly one row when coverage is complete and
    /// `1 + missing + undeclared` when it is not.
    fn enforce_declared_cases(&mut self) {
        if self.declared.is_empty() {
            return;
        }
        // Owned, because the rows below borrow `self` mutably.
        let missing: Vec<String> = self.missing_cases().iter().map(|s| s.to_string()).collect();
        let undeclared: Vec<String> = self
            .undeclared_cases()
            .iter()
            .map(|s| s.to_string())
            .collect();
        let complete = missing.is_empty() && undeclared.is_empty();

        if !complete {
            println!();
            if !missing.is_empty() {
                println!(
                    "  DECLARED CASES MISSING ({} of {}): {}",
                    missing.len(),
                    self.declared.len(),
                    missing.join(", ")
                );
            }
            if !undeclared.is_empty() {
                println!(
                    "  CASES NEVER DECLARED ({}): {}",
                    undeclared.len(),
                    undeclared.join(", ")
                );
            }
        }
        for case in &missing {
            let rows = self.rows_for(case) as f64;
            self.require_raw(case, METRIC_CASE_MISSING, false, rows);
        }
        for case in &undeclared {
            let rows = self.rows_for(case) as f64;
            self.require_raw(case, METRIC_CASE_UNDECLARED, false, rows);
        }
        let n = self.declared.len() as f64;
        self.require_raw(CASE_COVERAGE, METRIC_COVERAGE, complete, n);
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
    pub fn finish(mut self, out: &Path) -> bool {
        self.enforce_declared_cases();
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

    // ── The declared-case rule: expect_cases ─────────────────────────────────

    /// 1/4. **A complete matrix passes**, and the only thing coverage added is
    /// the single gate-level row that proves the rule ran.
    #[test]
    fn a_complete_declared_matrix_passes() {
        let cases = ["hllc/slipwall", "hllc/periodic", "rusanov/slipwall"];
        let mut res = Results::new("conservation").expect_cases(&cases);
        for c in cases {
            res.require(c, "steps_completed", true, 1000.0);
            res.note(c, "final_time", 0.25);
            res.check(c, "mass", 1e-15, 1e-11);
        }
        assert!(res.missing_cases().is_empty());
        assert!(res.undeclared_cases().is_empty());
        assert_eq!((res.checks(), res.failed()), (6, 0));
        assert!(res.verdict());

        let out = tmp("declared_complete");
        assert!(res.finish(&out), "a complete declared matrix must PASS");
        let text = std::fs::read_to_string(out.join("conservation.csv")).unwrap();
        let lines: Vec<&str> = text.trim_end().split('\n').collect();
        // 3 cases x 3 rows, plus exactly one coverage row.
        assert_eq!(lines.len(), 1 + 9 + 1);
        let cov = fields(lines[10]);
        assert_eq!(cov[1], CASE_COVERAGE);
        assert_eq!(cov[2], METRIC_COVERAGE);
        assert_eq!(
            cov[3], "3.00000000000000000e0",
            "value is the declared count"
        );
        assert_eq!(cov[4], "", "the coverage row has no band");
        assert_eq!(cov[5], "PASS");
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// 2/4. **A matrix missing one declared case FAILS at `finish`, and names
    /// it.** This is the whole point: every row that *did* arrive passes, and
    /// the old sink would have printed `6/6 checks passed -> PASS`.
    #[test]
    fn a_matrix_missing_one_declared_case_fails_at_finish_and_names_it() {
        let declared = ["hllc/slipwall", "hllc/periodic", "rusanov/slipwall"];
        let mut res = Results::new("conservation").expect_cases(&declared);
        // The `rusanov` half of the loop never ran — a cfg, an early return, a
        // scheme list that lost an entry. Nothing here fails on its own merits.
        for c in &declared[..2] {
            res.require(c, "steps_completed", true, 1000.0);
            res.check(c, "mass", 1e-15, 1e-11);
        }
        assert_eq!(res.failed(), 0, "no measurement failed");
        assert_eq!(res.checks(), 4);
        assert_eq!(res.missing_cases(), ["rusanov/slipwall"]);
        assert!(
            !res.verdict(),
            "`verdict` must already know, so it can never disagree with `finish`"
        );

        let out = tmp("declared_missing");
        assert!(!res.finish(&out), "a lost case must FAIL the gate");
        let text = std::fs::read_to_string(out.join("conservation.csv")).unwrap();
        let lines: Vec<&str> = text.trim_end().split('\n').collect();
        // The missing case is NAMED, in the case column, with a FAIL status and
        // a value of 0 rows ("the case never ran at all").
        let miss = fields(lines[5]);
        assert_eq!(miss[1], "rusanov/slipwall");
        assert_eq!(miss[2], METRIC_CASE_MISSING);
        assert_eq!(miss[3], "0.00000000000000000e0");
        assert_eq!(miss[5], "FAIL");
        assert_eq!(fields(lines[6])[1], CASE_COVERAGE);
        assert_eq!(fields(lines[6])[5], "FAIL");
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// A declared case that got as far as its diagnostics and then returned
    /// before its `check` is still missing — a `note` is not a measurement.
    /// The row count in the `value` column is what tells the two apart.
    #[test]
    fn a_declared_case_with_only_note_rows_is_still_missing() {
        let mut res = Results::new("g").expect_cases(&["a", "b"]);
        res.check("a", "m", 0.0, 1.0);
        res.note("b", "final_time", 0.25);
        res.note("b", "cells_total", 4096.0);
        assert_eq!(res.missing_cases(), ["b"]);
        let out = tmp("declared_note_only");
        assert!(!res.finish(&out));
        let text = std::fs::read_to_string(out.join("g.csv")).unwrap();
        let miss = fields(text.trim_end().split('\n').nth(4).unwrap());
        assert_eq!((miss[1], miss[2]), ("b", METRIC_CASE_MISSING));
        assert_eq!(
            miss[3], "2.00000000000000000e0",
            "two rows arrived, neither gated: a case that ran and stopped early, \
             not a case that never ran"
        );
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// 3/4. **An undeclared case is reported, not silently accepted.** The
    /// symmetric half: a renamed or mistyped case would otherwise read as one
    /// quiet gap and one quiet addition.
    #[test]
    fn an_undeclared_case_is_reported_rather_than_silently_accepted() {
        let mut res = Results::new("freestream_uniform").expect_cases(&["hllc/periodic"]);
        res.check("hllc/periodic", "max_rel_drift", 1e-16, 1e-12);
        // A case nobody declared: here the gate grew a scheme without updating
        // its declaration. Its own numbers are fine.
        res.check("muscl_mc/periodic", "max_rel_drift", 1e-16, 1e-12);
        res.note("muscl_mc/periodic", "final_time", 0.25);
        assert_eq!(res.failed(), 0, "both measurements passed on their merits");
        assert!(res.missing_cases().is_empty());
        assert_eq!(res.undeclared_cases(), ["muscl_mc/periodic"]);
        assert!(!res.verdict());

        let out = tmp("declared_undeclared");
        assert!(!res.finish(&out));
        let text = std::fs::read_to_string(out.join("freestream_uniform.csv")).unwrap();
        let lines: Vec<&str> = text.trim_end().split('\n').collect();
        let extra = fields(lines[4]);
        assert_eq!(extra[1], "muscl_mc/periodic");
        assert_eq!(extra[2], METRIC_CASE_UNDECLARED);
        assert_eq!(extra[3], "2.00000000000000000e0", "it reported two rows");
        assert_eq!(extra[5], "FAIL");
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// A rename trips **both** halves at once, which is the point of having the
    /// second one.
    #[test]
    fn a_renamed_case_trips_both_halves() {
        let mut res = Results::new("g").expect_cases(&["hllc/slipwall"]);
        res.check("hllc/slip_wall", "mass", 0.0, 1e-11);
        assert_eq!(res.missing_cases(), ["hllc/slipwall"]);
        assert_eq!(res.undeclared_cases(), ["hllc/slip_wall"]);
        assert!(!res.verdict());
    }

    /// 4/4. **A gate that declares nothing keeps today's behaviour exactly**, so
    /// no existing caller changes meaning: same rows, same counts, same verdict,
    /// byte-identical CSV, and no coverage row.
    #[test]
    fn a_gate_that_declares_nothing_keeps_todays_behaviour_exactly() {
        let build = |declare: bool| {
            let mut res = Results::new("g");
            if declare {
                res = res.expect_cases::<&str>(&[]); // declaring an empty set is declaring nothing
            }
            res.require("c", "steps_completed", true, 1000.0);
            res.note("c", "final_time", 0.25);
            res.check("c", "max_rel_drift", 1e-16, 1e-12);
            res.check("d", "max_rel_drift", 1e-16, 1e-12);
            res
        };
        for declare in [false, true] {
            let res = build(declare);
            assert!(res.declared_cases().is_empty());
            assert!(res.missing_cases().is_empty());
            assert!(res.undeclared_cases().is_empty());
            assert_eq!((res.checks(), res.failed()), (3, 0));
            assert!(res.verdict());
            // No coverage row: four rows in, four rows out.
            let out = tmp(if declare { "nodecl_empty" } else { "nodecl" });
            let csv = res.csv();
            assert!(res.finish(&out));
            assert_eq!(csv, std::fs::read_to_string(out.join("g.csv")).unwrap());
            assert_eq!(csv.trim_end().split('\n').count(), 5);
            assert!(!csv.contains(CASE_COVERAGE));
            assert!(!csv.contains(METRIC_COVERAGE));
            std::fs::remove_dir_all(&out).unwrap();
        }
        // And the vacuity floor is untouched for an undeclared gate.
        let res = Results::new("empty");
        assert!(!res.verdict());
    }

    /// Declaring a case twice is declaring it once; the coverage row's count is
    /// the number of distinct cases.
    #[test]
    fn declaring_a_case_twice_declares_it_once() {
        let mut res = Results::new("g")
            .expect_cases(&["a", "b"])
            .expect_cases(&["b", "c"]);
        assert_eq!(res.declared_cases(), ["a", "b", "c"]);
        for c in ["a", "b", "c"] {
            res.check(c, "m", 0.0, 1.0);
        }
        assert!(res.verdict());
        assert_eq!(res.checks(), 3);
    }

    /// A declared gate that measured nothing at all names every case it lost,
    /// rather than reporting the single `0/0` it would have before.
    #[test]
    fn a_declared_gate_that_ran_no_cases_names_all_of_them() {
        let res = Results::new("conservation").expect_cases(&["a/1", "a/2", "b/1"]);
        assert_eq!(res.checks(), 0);
        assert!(!res.verdict());
        let out = tmp("declared_all_lost");
        assert!(!res.finish(&out));
        let text = std::fs::read_to_string(out.join("conservation.csv")).unwrap();
        let lines: Vec<&str> = text.trim_end().split('\n').collect();
        assert_eq!(lines.len(), 1 + 3 + 1);
        let named: Vec<&str> = lines[1..4].iter().map(|l| fields(l)[1]).collect();
        assert_eq!(named, ["a/1", "a/2", "b/1"]);
        for l in &lines[1..] {
            assert_eq!(fields(l)[5], "FAIL");
        }
        std::fs::remove_dir_all(&out).unwrap();
    }

    /// The coverage row's case name is reserved, so a gate cannot declare it and
    /// quietly satisfy its own coverage check with a row of its own.
    #[test]
    #[should_panic(expected = "reserved for the gate-level coverage row")]
    fn the_coverage_case_name_cannot_be_declared() {
        let _ = Results::new("g").expect_cases(&[CASE_COVERAGE]);
    }
}
