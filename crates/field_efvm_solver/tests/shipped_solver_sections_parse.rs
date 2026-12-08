//! Every `[solver]` section shipped in this repo must deserialise into
//! [`SolverConfig`].
//!
//! This is the other half of `field_efvm_solver`'s `solver_config_rejects_an_unknown_key`
//! unit test, and it exists because of it. `SolverConfig` is
//! `#[serde(deny_unknown_fields)]`, which is what makes a config asking for a
//! knob the solver does not have fail loudly instead of being silently dropped —
//! the defect that `muscl: bool` was: documented, written at 44 call sites, read
//! nowhere, so `muscl = true` in a TOML got a 1st-order run and no warning.
//!
//! The cost of that strictness is that a key left behind in a shipped
//! `config.toml` stops being a harmless no-op and becomes a hard error at
//! startup. `cargo test` does not run the config-driven examples, so nothing
//! else in the gate would catch it: the three examples that call
//! `cfg.section("solver")` (cylinder_drag_validation, sphere_drag_validation,
//! dkt_sedimentation) would fail only when someone ran them. This test parses
//! the sections at build time instead.
//!
//! It is deliberately a *scan*, not a list of three paths. A fourth
//! config-driven example added later is covered without anyone remembering to
//! come back here.

use field_efvm_solver::SolverConfig;
use std::path::{Path, PathBuf};

/// `crates/field_efvm_solver` -> the workspace root.
fn repo_root() -> PathBuf {
    let crate_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    crate_dir
        .parent()
        .and_then(Path::parent)
        .expect("field_efvm_solver lives two levels below the workspace root")
        .to_path_buf()
}

/// Pull out the body of a `[solver]` table from a TOML document, as its own
/// document: everything after the `[solver]` header up to the next `[`-headed
/// line at column 0. Hand-rolled rather than parsed into a `toml::Value`
/// because the point is to feed `SolverConfig`'s own `Deserialize` impl the
/// same text `cfg.section("solver")` feeds it, including its comments.
fn solver_section(text: &str) -> Option<String> {
    let mut out = String::new();
    let mut inside = false;
    for line in text.lines() {
        let t = line.trim_start();
        if t.starts_with('[') {
            // A nested `[solver.x]` table would belong to the section, but no
            // config here has one; treat any header as the end and let the
            // assertion below fail loudly if that ever changes.
            if inside {
                break;
            }
            inside = t.starts_with("[solver]");
            continue;
        }
        if inside {
            out.push_str(line);
            out.push('\n');
        }
    }
    inside.then_some(out)
}

#[test]
fn every_shipped_solver_section_parses() {
    let examples = repo_root().join("examples");
    assert!(
        examples.is_dir(),
        "expected the workspace's examples/ at {}; if the layout moved, fix this \
         test rather than deleting it — it is the only thing that parses the \
         shipped [solver] sections",
        examples.display(),
    );

    let mut checked = Vec::new();
    let mut dirs: Vec<_> = std::fs::read_dir(&examples)
        .expect("read examples/")
        .filter_map(Result::ok)
        .map(|e| e.path())
        .collect();
    dirs.sort();
    for dir in dirs {
        let cfg = dir.join("config.toml");
        if !cfg.is_file() {
            continue;
        }
        let text = std::fs::read_to_string(&cfg).expect("read a config.toml");
        let Some(section) = solver_section(&text) else {
            continue; // no [solver] table: not a field_efvm_solver-driven example
        };
        // `poisson_mms` has a `[solver]` table of multigrid settings that is not
        // a `SolverConfig` and is never deserialised as one. Recognise it by its
        // own keys rather than by name, so a second such example needs no edit.
        if section.contains("max_iters") || section.contains("jacobi_omega") {
            continue;
        }
        match toml::from_str::<SolverConfig>(&section) {
            Ok(parsed) => {
                assert!(
                    parsed.cfl > 0.0,
                    "{}: [solver] parsed but gave a non-positive CFL {}",
                    cfg.display(),
                    parsed.cfl,
                );
                checked.push(cfg);
            }
            Err(e) => panic!(
                "{}: its [solver] section no longer deserialises into SolverConfig: \
                 {e}\n\nSolverConfig is deny_unknown_fields, so a key the struct \
                 does not have is an error here and at run time. Either the key \
                 belongs in this example's own config struct, or the solver needs \
                 to grow the field — reconstruction order, in particular, is \
                 selected by adding MusclPlugin, not by a [solver] key.",
                cfg.display(),
            ),
        }
    }

    // Three examples call `cfg.section("solver")` today. Asserting a floor (not
    // an exact count) keeps this honest without making a new example a failure.
    assert!(
        checked.len() >= 3,
        "expected at least the three config-driven examples' [solver] sections to \
         be found and parsed, got {}: {checked:?}. A scan that silently finds \
         nothing is not a gate.",
        checked.len(),
    );
}
