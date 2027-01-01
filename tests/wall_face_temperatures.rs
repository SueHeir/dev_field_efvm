#![cfg(feature = "mpi_backend")]

use field_core::{BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh};
use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, RadiativeEquilibriumWall,
};
use field_efvm_eos::Viscosity;
use field_efvm_solver::IdealGasPlugin;
use field_efvm_state::{CfdState, ConsVar, WallFaceTemperatures};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use std::process::Command;

struct Strip(bool);

impl Plugin for Strip {
    fn build(&self, app: &mut App) {
        let grid = ForestGrid::new(ForestLayout {
            trees_x: if self.0 { 1 } else { 8 },
            trees_y: 1,
            trees_z: 1,
            xmin: 0.0,
            xmax: if self.0 { 1.0 } else { 8.0 },
            ymin: 0.0,
            ymax: 1.0,
            zmin: 0.0,
            zmax: 1.0,
            min_level: 0,
        })
        .expect("forest");
        app.add_resource(ForestMesh::new(grid));
        field_core::register_field_data!(app, CfdState::default());
        app.add_setup_system(
            field_core::resize_fields::<ForestMesh>,
            grass_app::ScheduleSetupSet::Setup,
        );
    }

    fn provides(&self) -> Vec<&str> {
        vec!["mesh", "field_efvm_state"]
    }
}

/// What this rank saw, one line each.
fn check_strip(single: bool, seen: &mut Vec<String>) {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(Strip(single))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<ForestMesh>::new(
            BoundaryRegistry::default()
                .with(BoundarySide::XLo, IsothermalWall::stationary(300.0))
                .with(BoundarySide::XHi, RadiativeEquilibriumWall::new(0.85)),
        ));
    app.add_resource(Viscosity::Constant(1e-5));
    app.prepare();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    if !single {
        seen.push(format!("size {}", comm.size()));
    }
    drop(comm);
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        reg.expect_mut::<CfdState>("CfdState")
            .u
            .fill(ConsVar::new(1.0, 0.0, 0.0, 0.0, 2.0e6));
    }
    app.run();
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let walls = app.get_resource_ref::<WallFaceTemperatures>().unwrap();
    let mut seams = 0;
    mesh.for_each_face(&mut |f| {
        let t = walls.get(f.owner, f.other, &state.u[f.other]);
        match f.patch.map(|p| BoundarySide::from_index(p).unwrap()) {
            Some(BoundarySide::XLo) => assert_eq!(t, Some(300.0)),
            Some(BoundarySide::XHi) => assert!(t.unwrap() > 0.0),
            _ => assert_eq!(t, None),
        }
        if let Some(value) = t {
            seen.push(format!("wall {single} {:?} {}", f.patch, value.to_bits()));
        }
        if f.patch.is_none() && !mesh.is_local_cell(f.other) {
            seams += 1;
        }
    });
    if single && mesh.n_local_cells() == 0 {
        seen.push("empty rank".into());
    }
    if !single && seams > 0 {
        seen.push("rank seam".into());
    }
}

#[test]
fn wall_face_temperatures_across_ranks() {
    const CHILD: &str = "WALL_FACE_TEMPERATURE_CHILD";
    if let Ok(dir) = std::env::var(CHILD) {
        let mut seen = Vec::new();
        check_strip(false, &mut seen);
        check_strip(true, &mut seen);
        let comm = CommResource(Box::new(grass_mpi::MpiCommBackend::new(grass_mpi::get_mpi_world())));
        std::fs::write(format!("{dir}/{}", comm.rank()), seen.join("\n")).unwrap();
        drop(comm);
        grass_mpi::finalize_mpi();
        return;
    }
    let mut reference = Vec::new();
    for n in [1, 2, 4] {
        // Each rank writes a file of its own: mpirun can put the output of one rank inside a line of
        // another, and text from stderr into stdout.
        let dir = format!("{}/wall_face_temperatures_{n}", env!("CARGO_TARGET_TMPDIR"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let output = Command::new("mpirun")
            .args(["--timeout", "60", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .arg("--nocapture")
            .env(CHILD, &dir)
            .output()
            .expect("mpirun");
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let out: Vec<_> = (0..n)
            .map(|rank| std::fs::read_to_string(format!("{dir}/{rank}")).unwrap())
            .collect();
        let out = out.join("\n");
        let size = format!("size {n}");
        assert_eq!(out.lines().filter(|l| *l == size).count(), n, "{out}");
        assert_eq!(out.lines().filter(|l| *l == "empty rank").count(), n - 1);
        let mut values: Vec<_> = out
            .lines()
            .filter(|l| l.starts_with("wall "))
            .map(str::to_owned)
            .collect();
        values.sort();
        if n == 1 {
            assert_eq!(values.len(), 4);
            reference = values;
        } else {
            assert!(out.contains("rank seam"));
            assert_eq!(values, reference);
        }
    }
}
