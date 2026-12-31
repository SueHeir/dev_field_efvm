//! `bench_cfl_diffusive_gate` — the cheap gate of `bench_cfl_diffusive_limit`,
//! on its own.
//!
//! The diffusive (viscous + Fourier-conduction) time-step limit must scale as
//! `1/Pr` across `Pr = 0.72, 0.2, 0.05`, must reduce to the momentum-only limit
//! when conduction is switched off, and must be the number *both* production CFL
//! systems actually use. The gates, their bands and the reasoning live in
//! `diffusive_gate.rs`, shared verbatim with `bench_cfl_diffusive_limit`, so
//! there is one definition and one band.
//!
//! **Why this binary exists.** The claim it checks needs no MPI, no p4est and no
//! time integration — four scheduler passes over 1001 interior cells plus some
//! arithmetic. Bundled with the stability bisection it would inherit that run's
//! minutes of wall clock, and the cheap half of the benchmark would stop being a
//! thing CI can afford on every push. Split out, it runs on the default feature
//! set in well under a second.
//!
//! ```sh
//! cargo run --release -p dev_field_efvm --example bench_cfl_diffusive_gate \
//!   -- examples/bench_cfl_diffusive_limit/results_gate.json
//! ```
//!
//! Exit status: **0** PASS, **1** FAIL (ran, outside a band), **3** INCOMPLETE
//! (the wall-clock cap was hit; never reported as PASS).

#[path = "diffusive_gate.rs"]
mod diffusive_gate;

use std::path::PathBuf;

fn main() {
    let out = PathBuf::from(
        std::env::args()
            .nth(1)
            .unwrap_or_else(|| "examples/bench_cfl_diffusive_limit/results_gate.json".into()),
    );

    println!("=== bench_cfl_diffusive_gate ===");
    println!("GATE: diffusive dt limit — 1/Pr scaling, conduction-off reduction, both CFL paths\n");
    let gate = diffusive_gate::run(Some(&out));
    println!("\ncfl_diffusive_limit_gate: {}", gate.verdict());
    std::process::exit(gate.exit_code());
}
