//! The p4est-backed adaptive run: the same Euler physics, the same boundary
//! rule, on `field_p4est::ForestMesh` with solution-adaptive regridding.
//!
//! The adaptation cycle, every `--regrid-every` full RK3 steps:
//!
//! 1. snapshot the conserved state and the current cell geometry;
//! 2. build a lattice at the finest spacing ([`SlotMap`]) over that geometry;
//! 3. tag slots from a normalised-jump indicator on ρ and p, then dilate the
//!    tag set by `--buffer` slots so a feature cannot outrun its refinement
//!    between regrids;
//! 4. coarsen every untagged family to the base level, then refine every tagged
//!    cell to `--levels`; p4est 2:1-balances afterwards;
//! 5. transfer the snapshot onto the new mesh as the exact volume average over
//!    the finest-level slots each new cell covers — mass-conserving to
//!    round-off in both directions.
//!
//! **A cost caveat, stated up front:** p4est here is p8est, a 3-D octree. A
//! refinement level splits z as well as x and y, so a level-L refined region of
//! this nominally 2-D problem carries 2^L redundant z layers. The adaptive run
//! therefore does more work per unit of resolved area than a 2-D block-AMR code
//! would; cell counts below are reported as they are, not normalised away.

use std::time::Instant;

use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    CfdCorePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig, SolverState,
};
use cfd_state::{CfdState, ConsVar};
use field_core::{
    AdaptiveMesh, CartesianMesh, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;

use crate::dmr;
use crate::grid::{transfer_cells, CellBox, SlotMap};
use crate::{
    advance_to, gas, sample_all, total_mass, with_resource_mut, DmrBoundaryPlugin, Options,
    RunResult, DOMAIN_X, DOMAIN_Y,
};

/// Adds the forest mesh as a resource and satisfies the `"mesh"` contract.
struct ForestMeshPlugin(std::sync::Mutex<Option<ForestMesh>>);

impl Plugin for ForestMeshPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.0.lock().expect("forest mesh lock").take().expect("forest mesh taken twice"));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh"]
    }
}

/// z extent of the slab: exactly one base cell, so the base grid is one cell
/// thick and `ForestLayout::validate`'s cubic-cell requirement holds.
fn z_extent(o: &Options) -> f64 {
    1.0 / o.n as f64
}

fn base_forest(o: &Options) -> ForestMesh {
    let layout = ForestLayout {
        trees_x: (DOMAIN_X * o.n as f64).round() as i32,
        trees_y: (DOMAIN_Y * o.n as f64).round() as i32,
        trees_z: 1,
        xmin: 0.0,
        xmax: DOMAIN_X,
        ymin: 0.0,
        ymax: DOMAIN_Y,
        zmin: 0.0,
        zmax: z_extent(o),
        min_level: 0,
    };
    let mut grid = ForestGrid::new(layout).expect("p4est forest");
    grid.refine(0, |_, _, _, _| false); // build the p4est mesh at the base level
    ForestMesh::new(grid)
}

/// Normalised-jump refinement indicator per local cell.
///
/// `max over the x/y face neighbours of |Δρ|/(ρ_a+ρ_b) and |Δp|/(p_a+p_b)` — a
/// scale-free number in [0,1] that is large at shocks (the incident shock gives
/// ≈0.70 in ρ) and still non-zero at a slip line, which jumps in ρ but not in p
/// and would be missed by a pressure-only sensor. The z axis is skipped: the
/// flow is z-invariant by construction, so a z jump would only ever be noise.
fn indicator<M: CartesianMesh>(mesh: &M, u: &[ConsVar], eos: &IdealGas) -> Vec<f64> {
    let n = mesh.n_cells_total();
    let p: Vec<f64> = u.iter().map(|c| if c.rho > 0.0 { eos.pressure(c) } else { 0.0 }).collect();
    let mut ind = vec![0.0f64; n];
    for c in 0..n {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let mut m = 0.0f64;
        for axis in 0..2 {
            for hi in [false, true] {
                for &nb in mesh.axis_neighbors(c, axis, hi) {
                    let (ra, rb) = (u[c].rho, u[nb].rho);
                    if ra + rb > 0.0 {
                        m = m.max((ra - rb).abs() / (ra + rb));
                    }
                    let (pa, pb) = (p[c], p[nb]);
                    if pa + pb > 0.0 {
                        m = m.max((pa - pb).abs() / (pa + pb));
                    }
                }
            }
        }
        ind[c] = m;
    }
    ind
}

/// Paint the per-cell indicator onto the finest-level lattice, threshold it, and
/// dilate by `buffer` slots in x and y.
fn tag_slots(slots: &SlotMap, ind: &[f64], refine_tol: f64, buffer: usize) -> Vec<bool> {
    let [nx, ny, nz] = slots.dims;
    let mut tag = vec![false; nx * ny * nz];
    for i in 0..nx {
        for j in 0..ny {
            for k in 0..nz {
                let s = slots.slot(i, j, k);
                let c = slots.cell_of_slot[s];
                if c != usize::MAX && ind[c] > refine_tol {
                    tag[s] = true;
                }
            }
        }
    }
    if buffer == 0 {
        return tag;
    }
    // Separable dilation: x then y (z is a single logical layer of the 2-D flow).
    let mut out = tag.clone();
    for j in 0..ny {
        for k in 0..nz {
            for i in 0..nx {
                if !tag[slots.slot(i, j, k)] {
                    continue;
                }
                let lo = i.saturating_sub(buffer);
                let hi = (i + buffer).min(nx - 1);
                for ii in lo..=hi {
                    out[slots.slot(ii, j, k)] = true;
                }
            }
        }
    }
    let mid = out.clone();
    for i in 0..nx {
        for k in 0..nz {
            for j in 0..ny {
                if !mid[slots.slot(i, j, k)] {
                    continue;
                }
                let lo = j.saturating_sub(buffer);
                let hi = (j + buffer).min(ny - 1);
                for jj in lo..=hi {
                    out[slots.slot(i, jj, k)] = true;
                }
            }
        }
    }
    out
}

fn cons_add(a: ConsVar, b: ConsVar) -> ConsVar {
    ConsVar::new(a.rho + b.rho, a.rho_u + b.rho_u, a.rho_v + b.rho_v, a.rho_w + b.rho_w, a.rho_e + b.rho_e)
}

fn cons_scale(a: ConsVar, s: f64) -> ConsVar {
    ConsVar::new(a.rho * s, a.rho_u * s, a.rho_v * s, a.rho_w * s, a.rho_e * s)
}

/// Finest-level lattice dimensions for this run.
fn lattice_dims(o: &Options) -> [usize; 3] {
    let nf = o.finest_n();
    [
        (DOMAIN_X * nf as f64).round() as usize,
        (DOMAIN_Y * nf as f64).round() as usize,
        (z_extent(o) * nf as f64).round() as usize,
    ]
}

/// One adaptation cycle. Returns the relative mass change it caused.
fn regrid(app: &mut App, o: &Options, eos: &IdealGas) -> f64 {
    let (old_geom, old_u, ind, mass_old) = {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let geom = mesh.interior_geometry();
        let u: Vec<ConsVar> = (0..geom.len()).map(|c| state.u[c]).collect();
        let ind = indicator(&*mesh, &state.u, eos);
        let m = total_mass(&*mesh, &state.u);
        (geom, u, ind, m)
    };

    let dims = lattice_dims(o);
    let slots = SlotMap::build(
        &old_geom,
        [0.0, 0.0, 0.0],
        [DOMAIN_X, DOMAIN_Y, z_extent(o)],
        dims,
    );
    let tag = tag_slots(&slots, &ind, o.refine_tol, o.buffer);
    let tagged_at = |cx: f64, cy: f64, cz: f64| -> bool {
        let mut idx = [0usize; 3];
        let dom = [DOMAIN_X, DOMAIN_Y, z_extent(o)];
        let p = [cx, cy, cz];
        for a in 0..3 {
            let f = (p[a] / dom[a] * dims[a] as f64).floor();
            if f < 0.0 || f >= dims[a] as f64 {
                return false;
            }
            idx[a] = f as usize;
        }
        tag[slots.slot(idx[0], idx[1], idx[2])]
    };

    with_resource_mut::<ForestMesh, _>(app, |mesh| {
        mesh.coarsen(0, |cx, cy, cz, _h| !tagged_at(cx, cy, cz));
        mesh.refine(o.levels as i32, |cx, cy, cz, _h| tagged_at(cx, cy, cz));
    });

    let (new_cells, n_total) = {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        (mesh.interior_geometry(), mesh.n_cells_total())
    };
    let new_u: Vec<ConsVar> = transfer_cells(
        &slots,
        &old_u,
        &new_cells,
        ConsVar::ZERO,
        cons_add,
        cons_scale,
    );

    let mass_new = {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        reg.resize_all(n_total);
        let mut state = reg.get_mut::<CfdState>().unwrap();
        for (c, v) in new_u.iter().enumerate() {
            state.u[c] = *v;
        }
        drop(state);
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        total_mass(&*mesh, &state.u)
    };
    (mass_new - mass_old).abs() / mass_old
}

/// Build and run the adaptive case.
pub fn run(o: &Options) -> RunResult {
    let eos = gas();
    let mesh = base_forest(o);
    println!(
        "  p4est base forest: {} leaves ({}x{}x1 trees, z slab {:.6})",
        mesh.n_local_cells(),
        (DOMAIN_X * o.n as f64).round() as usize,
        o.n,
        z_extent(o)
    );

    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.add_plugins(FieldRegistryPlugin);
    app.add_plugins(ForestMeshPlugin(std::sync::Mutex::new(Some(mesh))));
    app.add_plugins(IdealGasPlugin);
    app.add_resource(eos);
    app.add_resource(EosResource(std::sync::Arc::new(eos)));
    app.add_plugins(IntegratorPlugin::rk3());
    app.add_plugins(DmrBoundaryPlugin::<ForestMesh>(std::marker::PhantomData));
    app.add_plugins(MusclPlugin::<ForestMesh>::hllc().with_limiter(o.limiter));
    app.add_plugins(CfdCorePlugin::<ForestMesh>::new(
        SolverConfig { cfl: o.cfl, fixed_dt: None, viscous: false, muscl: true },
        move |x| dmr::initial_state(&eos, x),
    ));
    app.prepare();

    // Adapt once on the initial condition so the run starts with the shock
    // already refined, then take the initial mass on that mesh.
    let mut regrid_residual = regrid(&mut app, o, &eos);
    let mut n_regrids = 1u64;

    let mass_initial = {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        total_mass(&*mesh, &state.u)
    };

    let t0 = Instant::now();
    let every = o.regrid_every.max(1);
    let steps = advance_to(&mut app, o.t_final, |app, step| {
        if step % 200 == 0 {
            let (t, dt) = {
                let ss = app.get_resource_ref::<SolverState>().unwrap();
                (ss.time, ss.dt)
            };
            let n = app.get_resource_ref::<ForestMesh>().unwrap().n_local_cells();
            println!("  step {step:6}  t = {t:.6}  dt = {dt:.3e}  cells = {n}");
        }
        if step % every == 0 {
            let r = regrid(app, o, &eos);
            n_regrids += 1;
            if r > regrid_residual {
                regrid_residual = r;
            }
        }
    });
    let wall_s = t0.elapsed().as_secs_f64();

    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mass_final = total_mass(&*mesh, &state.u);
    let mass_outflow = app.get_resource_ref::<dmr::MassBudget>().unwrap().outflow;
    let time = app.get_resource_ref::<SolverState>().unwrap().time;

    let cells: Vec<CellBox> = mesh.interior_geometry();
    let rho_cell: Vec<f64> = (0..cells.len()).map(|c| state.u[c].rho).collect();
    let rhov_cell: Vec<f64> = (0..cells.len()).map(|c| state.u[c].rho_v).collect();
    let level_cell: Vec<f64> = (0..cells.len()).map(|c| mesh.cell_level(c) as f64).collect();
    let (rho, rhov, lvl, snx, sny) =
        sample_all(o, &cells, &rho_cell, &rhov_cell, &level_cell, z_extent(o));

    let nf = o.finest_n();
    RunResult {
        steps,
        time,
        wall_s,
        n_cells: mesh.n_local_cells(),
        n_cells_equiv_uniform: (DOMAIN_X * nf as f64).round() as usize * nf,
        mass_initial,
        mass_final,
        mass_outflow,
        mass_residual: (mass_final - mass_initial + mass_outflow).abs() / mass_initial,
        regrid_mass_residual: regrid_residual,
        n_regrids,
        rho,
        rhov,
        level: lvl,
        sample_nx: snx,
        sample_ny: sny,
    }
}
