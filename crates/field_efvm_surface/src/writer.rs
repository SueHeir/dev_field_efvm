//! The on-disk hand-off: one CSV row per wall station.
//!
//! This is the format `dev_couple_dem_cfd` is expected to consume, and it is
//! specified in the `field_efvm_surface` crate-level rustdocs. Two rules make it safe to depend
//! on:
//!
//! 1. **Columns are addressed by name, never by position.** The header line names
//!    them; [`read_surface_loads_csv`] resolves indices from the header, so adding
//!    a column cannot break a reader.
//! 2. **Units are in the header comment and in the column names.** `tau_*` is
//!    Pa, `p_w` is Pa, `q_w` is W/m² positive into the wall, lengths are m.
//!
//! An absent heat flux is written as the empty string, *not* as `0` — a wall with
//! no known temperature has no measured heat flux, and the reader turns the empty
//! field back into `None`.

use std::fs::File;
use std::io::{BufRead, BufReader, Write};

use crate::{SurfaceLoad, SurfaceLoads};

/// Format version written into the header; bump on any breaking change.
pub const HANDOFF_VERSION: &str = "1";

const COLUMNS: &[&str] = &[
    "patch", "x", "y", "z", "nx", "ny", "nz", "area", "p_w", "tau_x", "tau_y", "tau_z", "tau_mag",
    "q_w", "rho", "T", "gas_speed", "mu", "n_samples",
];

/// Write the loads as CSV to any sink.
pub fn write_surface_loads_to<W: Write>(w: &mut W, loads: &SurfaceLoads) -> std::io::Result<()> {
    writeln!(w, "# field_efvm_surface surface-load hand-off v{HANDOFF_VERSION}")?;
    writeln!(
        w,
        "# units: x,y,z,area=m,m2  p_w,tau_*=Pa  q_w=W/m2 (positive INTO the wall)  \
         rho=kg/m3  T=K  gas_speed=m/s  mu=Pa.s"
    )?;
    writeln!(w, "# n_stations={} n_missed={}", loads.loads.len(), loads.n_missed)?;
    writeln!(w, "{}", COLUMNS.join(","))?;
    for l in &loads.loads {
        let q = match l.heat_flux {
            Some(q) => format!("{q:.10e}"),
            None => String::new(),
        };
        writeln!(
            w,
            "{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},\
             {:.10e},{:.10e},{:.10e},{},{:.10e},{:.10e},{:.10e},{:.10e},{}",
            l.patch,
            l.position[0],
            l.position[1],
            l.position[2],
            l.normal[0],
            l.normal[1],
            l.normal[2],
            l.area,
            l.pressure,
            l.shear[0],
            l.shear[1],
            l.shear[2],
            l.shear_magnitude,
            q,
            l.density,
            l.temperature,
            l.gas_speed,
            l.mu,
            l.n_samples,
        )?;
    }
    Ok(())
}

/// Path wrapper around [`write_surface_loads_to`].
pub fn write_surface_loads_csv(path: &str, loads: &SurfaceLoads) -> std::io::Result<()> {
    let mut f = File::create(path)?;
    write_surface_loads_to(&mut f, loads)
}

/// Read a hand-off CSV back. Columns are resolved **by name** from the header,
/// so a file with extra or reordered columns still reads.
pub fn read_surface_loads_csv(path: &str) -> std::io::Result<SurfaceLoads> {
    let f = BufReader::new(File::open(path)?);
    let mut header: Option<Vec<String>> = None;
    let mut out = SurfaceLoads::default();
    let mut n_missed = 0usize;
    for line in f.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        if let Some(rest) = t.strip_prefix('#') {
            if let Some(v) = rest.split_whitespace().find_map(|kv| kv.strip_prefix("n_missed=")) {
                n_missed = v.parse().unwrap_or(0);
            }
            continue;
        }
        if header.is_none() {
            header = Some(t.split(',').map(|s| s.trim().to_string()).collect());
            continue;
        }
        let h = header.as_ref().expect("header seen");
        let f: Vec<&str> = t.split(',').map(|s| s.trim()).collect();
        let col = |name: &str| -> Option<&str> { h.iter().position(|c| c == name).and_then(|i| f.get(i).copied()) };
        let num = |name: &str| -> f64 { col(name).and_then(|s| s.parse().ok()).unwrap_or(f64::NAN) };
        out.loads.push(SurfaceLoad {
            patch: col("patch").and_then(|s| s.parse().ok()).unwrap_or(0),
            position: [num("x"), num("y"), num("z")],
            normal: [num("nx"), num("ny"), num("nz")],
            area: num("area"),
            pressure: num("p_w"),
            shear: [num("tau_x"), num("tau_y"), num("tau_z")],
            shear_magnitude: num("tau_mag"),
            heat_flux: col("q_w").filter(|s| !s.is_empty()).and_then(|s| s.parse().ok()),
            density: num("rho"),
            temperature: num("T"),
            gas_speed: num("gas_speed"),
            mu: num("mu"),
            n_samples: col("n_samples").and_then(|s| s.parse().ok()).unwrap_or(0),
        });
    }
    out.n_missed = n_missed;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_loads() -> SurfaceLoads {
        SurfaceLoads {
            loads: vec![
                SurfaceLoad {
                    patch: 2,
                    position: [0.1, 0.0, 0.0],
                    normal: [0.0, 1.0, 0.0],
                    area: 1.5e-4,
                    pressure: 98765.4321,
                    shear: [1.25, 0.0, -0.5],
                    shear_magnitude: 1.3462912017836257,
                    heat_flux: Some(4321.5),
                    density: 1.17,
                    temperature: 301.5,
                    gas_speed: 12.5,
                    mu: 1.85e-5,
                    n_samples: 2,
                },
                SurfaceLoad {
                    patch: 2,
                    position: [0.2, 0.0, 0.0],
                    normal: [0.0, 1.0, 0.0],
                    area: 1.5e-4,
                    pressure: 97000.0,
                    shear: [2.0, 0.0, 0.0],
                    shear_magnitude: 2.0,
                    heat_flux: None,
                    density: 1.16,
                    temperature: 302.0,
                    gas_speed: 13.0,
                    mu: 1.86e-5,
                    n_samples: 1,
                },
            ],
            n_missed: 7,
        }
    }

    #[test]
    fn csv_round_trips_including_absent_heat_flux() {
        let a = sample_loads();
        let dir = std::env::temp_dir().join(format!("cfd_surface_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("loads.csv");
        let ps = p.to_str().unwrap();
        write_surface_loads_csv(ps, &a).unwrap();
        let b = read_surface_loads_csv(ps).unwrap();
        assert_eq!(b.n_missed, 7);
        assert_eq!(b.loads.len(), 2);
        for (x, y) in a.loads.iter().zip(b.loads.iter()) {
            assert_eq!(x.patch, y.patch);
            assert_eq!(x.n_samples, y.n_samples);
            assert_eq!(x.heat_flux.is_none(), y.heat_flux.is_none());
            for d in 0..3 {
                assert!((x.position[d] - y.position[d]).abs() <= 1e-9 * x.position[d].abs().max(1e-9));
                assert!((x.shear[d] - y.shear[d]).abs() <= 1e-9 * x.shear[d].abs().max(1e-9));
            }
            assert!((x.pressure - y.pressure).abs() <= 1e-6);
            assert!((x.shear_magnitude - y.shear_magnitude).abs() <= 1e-9);
        }
        // An absent q_w is an empty field, not a zero.
        let text = std::fs::read_to_string(ps).unwrap();
        assert!(text.lines().last().unwrap().contains(",,"), "q_w not empty-coded");
        assert!(text.contains(&format!("hand-off v{HANDOFF_VERSION}")));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn reader_resolves_columns_by_name_not_position() {
        let dir = std::env::temp_dir().join(format!("cfd_surface_perm_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("perm.csv");
        // Columns deliberately reordered and one extra column added.
        std::fs::write(
            &p,
            "# n_missed=0\ntau_mag,extra,p_w,patch,x,y,z,nx,ny,nz,area\n3.5,zzz,1e5,4,1,2,3,0,1,0,0.25\n",
        )
        .unwrap();
        let r = read_surface_loads_csv(p.to_str().unwrap()).unwrap();
        assert_eq!(r.loads.len(), 1);
        assert_eq!(r.loads[0].patch, 4);
        assert!((r.loads[0].shear_magnitude - 3.5).abs() < 1e-12);
        assert!((r.loads[0].pressure - 1e5).abs() < 1e-6);
        assert!((r.loads[0].area - 0.25).abs() < 1e-12);
        std::fs::remove_dir_all(&dir).ok();
    }
}
