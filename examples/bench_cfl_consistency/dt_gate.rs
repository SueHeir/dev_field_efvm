//! `bench_cfl_dt_agreement` — the one cheap gate of `bench_cfl_consistency`,
//! on its own.
//!
//! `cfl_system` (structured, per-axis spacing) and `cfl_generic_system`
//! (`FvMesh`, face geometry) must return the **same** `dt` on the same
//! `UniformMesh` filled with the same state, at five cell aspect ratios
//! including 1:1:1, 1:2:4 and 1:1:16. Band: relative difference `<= 1e-13`.
//!
//! The gate itself lives in `dt_agreement.rs`, shared verbatim with the full
//! `bench_cfl_consistency` binary, so there is one definition and one band.
//!
//! **Why this binary exists.** The claim it checks needs no forest, no p4est, no
//! MPI and no time integration at all — it is two scheduler passes over a few
//! thousand cells. Bundled into the full binary it inherited
//! `required-features = ["mpi_backend"]` and a quarter-hour order ladder, so a
//! box without p4est skipped the one check that costs nothing, and CI's
//! every-push `smoke` set never ran it. Split out, it runs on the default
//! feature set in well under a second and is a `smoke` gate.
//!
//! ```sh
//! cargo run --release -p dev_field_efvm --example bench_cfl_dt_agreement \
//!   -- examples/bench_cfl_consistency/results_dt.json
//! ```
//!
//! Exit status: **0** PASS, **1** FAIL (ran, outside the band), **3**
//! INCOMPLETE (a per-case wall-clock cap was hit; never reported as PASS).

#[path = "dt_agreement.rs"]
mod dt_agreement;

use std::path::PathBuf;

fn main() {
    let out = PathBuf::from(
        std::env::args()
            .nth(1)
            .unwrap_or_else(|| "examples/bench_cfl_consistency/results_dt.json".into()),
    );

    println!("=== bench_cfl_dt_agreement ===");
    println!("GATE: cfl_system vs cfl_generic_system, same UniformMesh, same state\n");
    let gate = dt_agreement::run(Some(&out));
    println!("\ncfl_consistency_dt_agreement: {}", gate.verdict());
    std::process::exit(gate.exit_code());
}
