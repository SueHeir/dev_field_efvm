//! Re-measure the bow-shock standoff of arm (B)'s cylinder cases to **sub-cell**
//! precision, with the locator's own error bar, and compare it with Billig
//! (1967).
//!
//! # Why this exists
//!
//! Arm (C) of this bench originally reported the standoff straight out of
//! `bench_carbuncle`'s cylinder driver. That driver's front locator is
//! [`cfd_diag::FrontRule::HalfJumpCrossing`] in all but name: *the first cell
//! from the inflow whose pressure exceeds `p∞ + ½(p₂ − p∞)`*, reported at the
//! **cell centre**. That rule is the right one for the carbuncle diagnostics it
//! was written for — it is monotone, it never reports a position it did not see,
//! and the nose-protrusion band is in cells so the quantisation cancels. It is
//! the *wrong* rule for a standoff:
//!
//! * it is quantised to `Δx`, which is 10 % of the standoff itself at 20
//!   cells/D, and
//! * it is biased **upstream** by half the captured shock's width, because it
//!   fires on the first cell that has felt the shock at all rather than on the
//!   shock's centre. A more dissipative scheme therefore reports a larger
//!   standoff *because* it is more dissipative.
//!
//! Both biases are scheme-dependent, so the original arm (C) could not separate
//! "AUSM⁺-up places the shock further upstream" from "AUSM⁺-up smears the shock
//! over more cells". This binary separates them, and it does so **without
//! re-running any physics**: the stagnation-line profile it needs is already in
//! every cylinder JSON that arm (B) committed.
//!
//! # What it measures
//!
//! On the stagnation-line density profile (the `stagline` array of a cylinder
//! JSON, exported to a text file by `sweep.py --standoff`):
//!
//! 1. [`cfd_diag::FrontRule::HalfJumpCrossing`] on **pressure**, in
//!    [`cfd_diag::SearchWindow::billig_blunt_body`]. This must reproduce the
//!    driver's own `standoff` field exactly; it is printed as a cross-check, and
//!    a mismatch is reported as a failure of this tool, not of the scheme.
//! 2. [`cfd_diag::FrontRule::GradientMax`] on **density**, same window, with the
//!    detection floor `g_min = 0.1 ρ∞ / Δx` — the convention
//!    `bench_billig_standoff` declared (its `main.rs`, `let g_min = 0.1 *
//!    rho_inf / dx`), reused verbatim rather than re-chosen here. This is the
//!    density-gradient maximum with parabolic sub-cell refinement.
//! 3. The captured front's **width**, as the width of the linear ramp that has
//!    the measured peak gradient and the Rankine–Hugoniot density jump:
//!    `w = (ρ₂/ρ∞ − 1) / (g_peak Δx)` cells. This is a shape measurement, not a
//!    fit parameter.
//! 4. The locator's **own noise and bias at that width**, from
//!    [`cfd_diag::measure_subcell_noise`] on a `Ramp` probe of width `w`,
//!    translated across one cell in 16 phases. A first-order scheme's shock is a
//!    ramp, and `GradientMax` is documented to be biased upstream by
//!    `(w − 4)/2` cells on a ramp wider than four cells — so this error bar is
//!    the honest one for *this* measurement, and it is measured rather than
//!    assumed.
//!
//! # What it does not do
//!
//! It does not gate. The ±5 % band on `Δ/R` it reports against is
//! `bench_billig_standoff`'s, justified there by bracketing the only two numbers
//! Billig attaches to the word "close" (0.9–1.5 % consistency with theory,
//! 9.1 % "relatively unimportant"). That bench is **not on `main`**, its grids
//! are its own, and the two grids here (20 and 40 cells/D) are arm (B)'s
//! carbuncle grids, not a convergence ladder. Reporting a verdict against a
//! borrowed band is informative; calling it a gate would not be.
//!
//! # Usage
//!
//! ```text
//! standoff_subcell --profile out/standoff/cyl_ausm_m10_n20.prof \
//!     --case cyl_ausm_m10_n20 --flux ausm --mach 10 --cells-per-d 20 \
//!     --dx 0.05 --radius 0.5 --gamma 1.4 --p-trigger 58.75 \
//!     --driver-standoff 0.325 --out out/json/standoff_cyl_ausm_m10_n20.json
//! ```
//!
//! The profile file is one `x  p/p∞  ρ/ρ∞` triple per line, `#` for comments.

use std::fmt::Write as _;
use std::path::PathBuf;

use cfd_diag::{
    locate_front, measure_subcell_noise, FrontRule, ProbeProfile, ProbeShape, Row, SearchWindow,
};

/// `bench_billig_standoff`'s detection floor, in units of `ρ∞` per cell.
const G_MIN_RHO_INF_PER_CELL: f64 = 0.1;
/// `bench_billig_standoff`'s pass band on `Δ/R`, borrowed for reporting only.
const BAND_REL: f64 = 0.05;
/// Sub-cell phases for the noise probe. 16 resolves a `±½`-cell quantisation to
/// better than 1/10 cell, which is an order below the effect being measured.
const NOISE_PHASES: usize = 16;
/// Row length for the noise probe. The front sits in the middle; 64 is plenty.
const NOISE_CELLS: usize = 64;

struct Args {
    profile: PathBuf,
    case: String,
    flux: String,
    mach: f64,
    cells_per_d: usize,
    dx: f64,
    radius: f64,
    gamma: f64,
    p_trigger: f64,
    driver_standoff: Option<f64>,
    out: Option<PathBuf>,
}

fn parse_args() -> Args {
    let mut a = Args {
        profile: PathBuf::new(),
        case: String::from("unnamed"),
        flux: String::from("unknown"),
        mach: f64::NAN,
        cells_per_d: 0,
        dx: f64::NAN,
        radius: f64::NAN,
        gamma: 1.4,
        p_trigger: f64::NAN,
        driver_standoff: None,
        out: None,
    };
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        let need = |i: usize| -> String {
            argv.get(i + 1)
                .cloned()
                .unwrap_or_else(|| panic!("{} needs a value", argv[i]))
        };
        match argv[i].as_str() {
            "--profile" => a.profile = PathBuf::from(need(i)),
            "--case" => a.case = need(i),
            "--flux" => a.flux = need(i),
            "--mach" => a.mach = need(i).parse().expect("--mach"),
            "--cells-per-d" => a.cells_per_d = need(i).parse().expect("--cells-per-d"),
            "--dx" => a.dx = need(i).parse().expect("--dx"),
            "--radius" => a.radius = need(i).parse().expect("--radius"),
            "--gamma" => a.gamma = need(i).parse().expect("--gamma"),
            "--p-trigger" => a.p_trigger = need(i).parse().expect("--p-trigger"),
            "--driver-standoff" => {
                a.driver_standoff = Some(need(i).parse().expect("--driver-standoff"))
            }
            "--out" => a.out = Some(PathBuf::from(need(i))),
            other => panic!("unknown argument {other}"),
        }
        i += 2;
    }
    assert!(!a.profile.as_os_str().is_empty(), "--profile is required");
    assert!(
        a.dx.is_finite() && a.dx > 0.0,
        "--dx is required and must be > 0"
    );
    assert!(
        a.radius.is_finite() && a.radius > 0.0,
        "--radius is required and must be > 0"
    );
    assert!(
        a.mach.is_finite() && a.mach > 1.0,
        "--mach is required and must be > 1"
    );
    assert!(a.p_trigger.is_finite(), "--p-trigger is required");
    a
}

/// Rankine–Hugoniot density ratio across a normal shock at `m`, `gamma`.
fn rh_density_ratio(m: f64, gamma: f64) -> f64 {
    ((gamma + 1.0) * m * m) / ((gamma - 1.0) * m * m + 2.0)
}

/// Billig (1967) cylinder standoff correlation, in mesh units.
fn billig_standoff(m: f64, radius: f64) -> f64 {
    0.386 * (4.67 / (m * m)).exp() * radius
}

fn main() {
    let a = parse_args();
    let text = std::fs::read_to_string(&a.profile)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", a.profile.display()));
    let mut xs: Vec<f64> = Vec::new();
    let mut p: Vec<f64> = Vec::new();
    let mut rho: Vec<f64> = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| {
                s.parse::<f64>()
                    .unwrap_or_else(|e| panic!("bad number {s:?}: {e}"))
            })
            .collect();
        assert_eq!(
            v.len(),
            3,
            "profile lines are `x p/p_inf rho/rho_inf`, got {line:?}"
        );
        xs.push(v[0]);
        p.push(v[1]);
        rho.push(v[2]);
    }
    assert!(xs.len() >= 5, "profile has {} samples, need >= 5", xs.len());

    // The stagnation row of this mesh sits (to rounding) on y = 0 — the cylinder
    // driver picks it that way and prints the check — so the window is the
    // y = 0 one. `billig_blunt_body` is bench_billig_standoff's own: 1.5 cells
    // of clearance from the immersed surface, shoulder cut at 0.25 R.
    let win = SearchWindow::billig_blunt_body(0.0, a.radius, a.dx);

    // (1) The driver's rule, reproduced. Pressure is already normalised by p_inf
    //     in the profile, and so is `--p-trigger`.
    let hj = locate_front(
        Row::new(&xs, &p, a.dx),
        &win,
        &FrontRule::HalfJumpCrossing {
            trigger: a.p_trigger,
        },
    );
    let delta_halfjump = hj.map(|h| -h.x - a.radius);

    // (2) The sub-cell measurement. Density is normalised by rho_inf, so the
    //     floor is literally 0.1 per cell.
    let g_min = G_MIN_RHO_INF_PER_CELL / a.dx;
    let gm = locate_front(
        Row::new(&xs, &rho, a.dx),
        &win,
        &FrontRule::GradientMax { g_min },
    );
    let delta_gradmax = gm.map(|h| -h.x - a.radius);

    // (3) Captured front width, from the measured peak gradient and the exact
    //     Rankine–Hugoniot jump the scheme is trying to capture.
    let drho = rh_density_ratio(a.mach, a.gamma) - 1.0;
    let width_cells = gm.map(|h| drho / (h.strength * a.dx));

    // (4) The locator's own bias and noise at that width.
    let noise = width_cells.map(|w| {
        measure_subcell_noise(
            // g_min = 0 on the probe: the probe is a noiseless unit jump, and
            // what is being measured is the refinement's error, not the floor.
            &FrontRule::GradientMax { g_min: 0.0 },
            &ProbeProfile::unit(ProbeShape::Ramp { width_cells: w }),
            NOISE_CELLS,
            NOISE_PHASES,
        )
    });

    let billig = billig_standoff(a.mach, a.radius);
    let rel = |d: Option<f64>| d.map(|v| (v - billig) / billig);

    // The error bar on the standoff, in mesh units: the locator's own worst-case
    // position error at this front width, plus its systematic part, both from
    // (4). Reported as a signed correction and a magnitude, never folded into
    // the measurement.
    let bias_len = noise.map(|n| n.mean_bias_cells * a.dx);
    let err_len = noise.map(|n| n.max_abs_cells * a.dx);

    println!(
        "# standoff_subcell: {} (flux={}, M={}, {} cells/D)",
        a.case, a.flux, a.mach, a.cells_per_d
    );
    println!(
        "# window: x <= {:.6}   g_min = {:.6} rho_inf/length",
        win.x_max, g_min
    );
    println!(
        "# Billig (1967): Delta = {billig:.6}  (Delta/R = {:.6})",
        billig / a.radius
    );
    match (hj, delta_halfjump) {
        (Some(h), Some(d)) => println!(
            "# half-jump (driver's rule): Delta = {d:.6}  cell {} at x = {:.6}  rel err {:+.1}%",
            h.index,
            h.x_cell,
            100.0 * (d - billig) / billig
        ),
        _ => println!("# half-jump (driver's rule): no front in window"),
    }
    match (gm, delta_gradmax) {
        (Some(h), Some(d)) => println!(
            "# gradient-max (sub-cell):  Delta = {d:.6}  cell {} at x = {:.6}  shift {:+.4} cell  \
             g_peak = {:.4}  rel err {:+.1}%",
            h.index,
            h.x_cell,
            h.subcell_shift,
            h.strength,
            100.0 * (d - billig) / billig
        ),
        _ => println!("# gradient-max (sub-cell):  no front in window"),
    }
    if let (Some(w), Some(n)) = (width_cells, noise) {
        println!(
            "# captured front width {w:.2} cells; locator bias {:+.3} cell, |err| <= {:.3} cell, \
             rms {:.3}, no_front {}/{}",
            n.mean_bias_cells, n.max_abs_cells, n.rms_cells, n.no_front, n.phases
        );
    }
    if let (Some(dh), Some(ds)) = (a.driver_standoff, delta_halfjump) {
        let agree = (dh - ds).abs() <= 1e-9;
        println!(
            "# CROSSCHECK against the committed driver `standoff` {dh:.6}: {}",
            if agree {
                "identical"
            } else {
                "MISMATCH — this tool is wrong, not the scheme"
            }
        );
        assert!(
            agree,
            "half-jump standoff {ds} does not reproduce the driver's committed {dh}; \
             the profile export or the window is wrong"
        );
    }

    let fj = |v: Option<f64>| {
        v.map(|x| format!("{x:.9e}"))
            .unwrap_or_else(|| "null".into())
    };
    let mut j = String::new();
    let _ = writeln!(j, "{{");
    let _ = writeln!(j, "  \"case\": \"{}\",", a.case);
    let _ = writeln!(j, "  \"arm\": \"standoff_subcell\",");
    let _ = writeln!(j, "  \"flux_key\": \"{}\",", a.flux);
    let _ = writeln!(j, "  \"mach\": {},", a.mach);
    let _ = writeln!(j, "  \"cells_per_d\": {},", a.cells_per_d);
    let _ = writeln!(j, "  \"dx\": {:.9e},", a.dx);
    let _ = writeln!(j, "  \"radius\": {:.9e},", a.radius);
    let _ = writeln!(j, "  \"gamma\": {},", a.gamma);
    let _ = writeln!(j, "  \"g_min\": {:.9e},", g_min);
    let _ = writeln!(j, "  \"window_x_max\": {:.9e},", win.x_max);
    let _ = writeln!(j, "  \"billig_standoff\": {billig:.9e},");
    let _ = writeln!(j, "  \"band_rel\": {BAND_REL},");
    let _ = writeln!(j, "  \"delta_halfjump\": {},", fj(delta_halfjump));
    let _ = writeln!(j, "  \"delta_gradmax\": {},", fj(delta_gradmax));
    let _ = writeln!(j, "  \"rel_err_halfjump\": {},", fj(rel(delta_halfjump)));
    let _ = writeln!(j, "  \"rel_err_gradmax\": {},", fj(rel(delta_gradmax)));
    let _ = writeln!(
        j,
        "  \"subcell_shift_cells\": {},",
        fj(gm.map(|h| h.subcell_shift))
    );
    let _ = writeln!(j, "  \"g_peak\": {},", fj(gm.map(|h| h.strength)));
    let _ = writeln!(
        j,
        "  \"rh_density_ratio\": {:.9e},",
        rh_density_ratio(a.mach, a.gamma)
    );
    let _ = writeln!(j, "  \"front_width_cells\": {},", fj(width_cells));
    let _ = writeln!(
        j,
        "  \"locator_bias_cells\": {},",
        fj(noise.map(|n| n.mean_bias_cells))
    );
    let _ = writeln!(
        j,
        "  \"locator_err_cells\": {},",
        fj(noise.map(|n| n.max_abs_cells))
    );
    let _ = writeln!(
        j,
        "  \"locator_rms_cells\": {},",
        fj(noise.map(|n| n.rms_cells))
    );
    let _ = writeln!(j, "  \"locator_bias_length\": {},", fj(bias_len));
    let _ = writeln!(j, "  \"locator_err_length\": {},", fj(err_len));
    let _ = writeln!(j, "  \"driver_standoff\": {}", fj(a.driver_standoff));
    let _ = writeln!(j, "}}");
    if let Some(path) = a.out {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).expect("create out dir");
        }
        std::fs::write(&path, &j).unwrap_or_else(|e| panic!("write {}: {e}", path.display()));
        println!("# wrote {}", path.display());
    } else {
        print!("{j}");
    }
}
