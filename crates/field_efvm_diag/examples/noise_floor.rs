//! Regenerate the two measured tables in `crates/field_efvm_diag/README.md`.
//!
//!     cargo run --release -p field_efvm_diag --example noise_floor
//!
//! Every number in the README's "Measured" section comes from here. If you
//! change a locator, run this, paste the tables back, and say in the commit
//! message which numbers moved — that is the whole contract between the code
//! and the band a benchmark gates at.

use field_efvm_diag::{
    measure_front_noise, measure_subcell_noise, FrontProbeGeometry, FrontRule, ProbeProfile,
    ProbeShape,
};

/// `bench_billig_standoff` case `m6_r20_hllc_fo`: standoff Δ/R and Billig
/// shock-curvature radius R_c/R at M = 6, on that case's domain.
const BILLIG_M6: (f64, f64, f64, f64) = (0.553, 1.129, -4.0, 3.0);

fn main() {
    let grad = FrontRule::GradientMax { g_min: 0.0 };

    println!("## single-row sub-cell quantisation (GradientMax, 64 phases, n = 128)\n");
    println!("| front shape | worst | rms | peak-to-peak | mean bias |");
    println!("|---|---|---|---|---|");
    for (name, sh) in shapes() {
        let p = ProbeProfile::unit(sh);
        let q = measure_subcell_noise(&grad, &p, 128, 64);
        println!(
            "| {name} | {:.5} | {:.5} | {:.5} | {:+.5} |",
            q.max_abs_cells, q.rms_cells, q.ptp_cells, q.mean_bias_cells
        );
    }

    println!("\n## single-row sub-cell quantisation (HalfJumpCrossing)\n");
    println!("| front shape | worst | rms | peak-to-peak | mean bias |");
    println!("|---|---|---|---|---|");
    for (name, sh) in shapes() {
        let p = ProbeProfile::unit(sh);
        let rule = FrontRule::HalfJumpCrossing { trigger: p.half_jump_level() };
        let q = measure_subcell_noise(&rule, &p, 128, 64);
        println!(
            "| {name} | {:.5} | {:.5} | {:.5} | {:+.5} |",
            q.max_abs_cells, q.rms_cells, q.ptp_cells, q.mean_bias_cells
        );
    }

    println!("\n## transverse floor at the bench_billig_standoff m6_r20 geometry\n");
    println!(
        "| cells/radius | probe front | position | roughness read | real dx/Rc | \
         locator excess | asymmetry | 10x band |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    let (delta, rc, x_lo, y_half) = BILLIG_M6;
    for cpr in [10usize, 20, 40, 80] {
        let geom = FrontProbeGeometry::billig(cpr, delta, rc, x_lo, y_half);
        for (name, sh) in shapes() {
            let p = ProbeProfile::unit(sh);
            let b = measure_front_noise(&grad, &p, &geom);
            println!(
                "| {cpr} | {name} | {:.4} | {:.4} | {:.4} | {:.4} | {:.2e} | {:.2} |",
                b.position_cells,
                b.roughness_cells,
                b.roughness_cells_exact,
                b.roughness_excess_cells(),
                b.asymmetry_cells,
                field_efvm_diag::tolerance_above_noise(b.roughness_cells, 10.0),
            );
        }
    }
    println!(
        "\nbench_billig_standoff m6_r20_hllc_fo measured rough_cells = 0.4646768 \
         against carbuncle_rough_tol = 0.5, and asym_cells = 0.0427790 against \
         carbuncle_asym_tol = 0.5 (data/case_m6_r20_hllc_fo.csv)."
    );
}

fn shapes() -> Vec<(&'static str, ProbeShape)> {
    vec![
        ("exact step", ProbeShape::Step),
        ("tanh, 1 cell", ProbeShape::Tanh { width_cells: 1.0 }),
        ("tanh, 2 cells", ProbeShape::Tanh { width_cells: 2.0 }),
        ("tanh, 3 cells", ProbeShape::Tanh { width_cells: 3.0 }),
        ("tanh, 4 cells", ProbeShape::Tanh { width_cells: 4.0 }),
        ("tanh, 8 cells", ProbeShape::Tanh { width_cells: 8.0 }),
        ("ramp, 2 cells", ProbeShape::Ramp { width_cells: 2.0 }),
        ("ramp, 4 cells", ProbeShape::Ramp { width_cells: 4.0 }),
        ("ramp, 8 cells", ProbeShape::Ramp { width_cells: 8.0 }),
    ]
}
