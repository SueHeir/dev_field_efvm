//! Making a decomposed run report the **whole body**, not one rank's share of it.
//!
//! # The defect this module exists to fix
//!
//! [`SurfaceLoads`](crate::SurfaceLoads) is a rank-local object: every method on
//! it ([`area`](crate::SurfaceLoads::area),
//! [`pressure_force`](crate::SurfaceLoads::pressure_force),
//! [`viscous_force`](crate::SurfaceLoads::viscous_force),
//! [`heat_load`](crate::SurfaceLoads::heat_load)) sums over the stations *this
//! rank* holds. On one rank that is the whole wall and the numbers are the body
//! force, the body moment and the body heat load. Under domain decomposition it
//! is a **partition-dependent fraction of them**, and nothing in the type says
//! so — a caller that printed `loads.viscous_force()` from a 4-rank run got a
//! quarter-ish of the drag and no warning. Every wall-pressure and
//! drag/heat-load number taken from a multi-rank run was wrong by an amount that
//! depended on how the ranks were cut.
//!
//! # The two halves of the fix
//!
//! **1. Exactly once.** Before anything can be summed across ranks, the global
//! station set has to be a partition of the wall — each surface element present
//! on exactly one rank. Two things threatened that:
//!
//! * [`stations_from_boundary`](crate::stations_from_boundary) indexed
//!   `mesh.dims()`, which is the **local** subdomain extent, so a rank whose
//!   subdomain does not touch the physical wall still manufactured a full plane
//!   of stations on its own interior *seam*. That was not a missing gather, it
//!   was fabricated wall: on 4 ranks split across the wall normal, 3 of them
//!   invented a wall where the fluid is. It is fixed at the source — that
//!   builder now returns no stations for a side this rank does not own, which it
//!   decides the way FIELD itself defines a physical-boundary face
//!   ([`FvMesh::for_each_face`](field_core::FvMesh::for_each_face):
//!   "a subdomain face that has an MPI neighbor is *not* a boundary face").
//!
//! * An **immersed** wall's stations come from `field_efvm_ibm`'s analytic marker list,
//!   which every rank holds in full. Gathering that naively would count every
//!   marker `size()` times. [`stations_owned_by_rank`] filters a station list to
//!   the stations this rank owns, by the one rule that is a partition of space
//!   independent of how the list was built: a station belongs to the rank that
//!   **owns the mesh cell nearest its position**. Cells are owned by exactly one
//!   rank, and "nearest cell to this point" is a function of the point alone, so
//!   the rule double-counts nothing and drops nothing that any rank owns.
//!
//! **2. The reduction.** [`gather_surface_totals`] reduces the integrated area,
//! pressure force, viscous force, moment about a chosen origin, heat load and
//! station counts across the communicator with `all_reduce`, returning the same
//! global [`SurfaceTotals`] on every rank. [`gather_surface_loads`] gathers the
//! whole station *set* to rank 0 — what a coupler that needs the footprint, not
//! just the resultant, has to have — in a canonical order that does not depend
//! on the rank count.
//!
//! # Determinism, stated precisely
//!
//! * [`gather_surface_loads`] + [`SurfaceLoads::sort_canonical`] is **order
//!   deterministic**: the gathered, sorted station list is the same sequence of
//!   stations for every rank count, so re-integrating it gives a result that is
//!   bitwise equal across rank counts *whenever the per-station loads are*
//!   (an analytic sampler; see `examples/bench_surface_loads_ranks`).
//! * [`gather_surface_totals`] uses `MPI_Allreduce`, whose summation order is
//!   the library's business. It agrees with the serial total **to round-off**,
//!   not bitwise, and the benchmark gates it that way rather than pretending
//!   otherwise.
//! * Against a *solver* field the per-station loads are only as rank-invariant as
//!   the solver, so neither path is guaranteed bitwise there and the gate says so.
//!   That is round-off, also for an immersed body: a decomposition that cannot give
//!   it is refused (see [`field_efvm_ibm::GhostCellIbmPluginFor`]).

use field_core::{StructuredMesh, Vec3};
use grass_mpi::CommBackend;

use crate::{SurfaceLoad, SurfaceLoads, WallStation, WallStations};

// ─── Integrated wall loads ───────────────────────────────────────────────────

/// The wall integrals: what a vehicle- or plate-level consumer actually reads.
///
/// Produced rank-locally by [`SurfaceLoads::totals`] and globally by
/// [`gather_surface_totals`]. The two are the same type on purpose — a caller
/// that forgets the gather gets a *local* total and the distinction is visible in
/// one place (`n_ranks`), rather than hidden inside a number that looks right.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceTotals {
    /// Point the moment is taken about [m].
    pub origin: Vec3,
    /// Stations contributing [-]. Global after a gather.
    pub n_stations: usize,
    /// Stations the probe could not measure at all [-].
    pub n_missed: usize,
    /// Stations that reported a heat flux [-]. `n_heat < n_stations` means the
    /// heat load is an integral over *part* of the wall, which is why it is
    /// carried next to it.
    pub n_heat: usize,
    /// Wetted area `Σ A` [m²].
    pub area: f64,
    /// `Σ −p n̂ A` [N] — the pressure force on the wall.
    pub pressure_force: Vec3,
    /// `Σ τ_w A` [N] — the viscous (skin-friction) force on the wall.
    pub viscous_force: Vec3,
    /// `Σ (x − origin) × (−p n̂ + τ_w) A` [N·m] — the moment of the **total**
    /// traction about `origin`.
    pub moment: Vec3,
    /// `Σ q_w A` over the stations that report one [W], positive into the wall.
    pub heat_load: f64,
    /// Peak `|τ_w|` [Pa] over the contributing stations.
    pub peak_shear: f64,
    /// `Σ |τ_w| A` [N]. Carried as a field, not derived, so that
    /// [`mean_shear`](Self::mean_shear) is the true area-weighted mean after a
    /// gather rather than an average of per-rank averages.
    pub shear_impulse: f64,
    /// How many ranks were reduced over. `1` for a local total, so a record
    /// written from a decomposed run says on its face whether it was gathered.
    pub n_ranks: i32,
}

impl SurfaceTotals {
    /// `pressure_force + viscous_force` [N] — the total force on the wall.
    pub fn force(&self) -> Vec3 {
        [
            self.pressure_force[0] + self.viscous_force[0],
            self.pressure_force[1] + self.viscous_force[1],
            self.pressure_force[2] + self.viscous_force[2],
        ]
    }
    /// Area-weighted mean `|τ_w|` [Pa]; `0.0` on an empty patch.
    pub fn mean_shear(&self) -> f64 {
        if self.area <= 0.0 {
            0.0
        } else {
            self.shear_impulse / self.area
        }
    }
}

impl SurfaceLoads {
    /// Moment of the total traction about `origin`, `Σ (x − origin) × (−p n̂ + τ) A`
    /// [N·m], over this rank's stations.
    pub fn moment(&self, origin: Vec3) -> Vec3 {
        let mut m = [0.0f64; 3];
        for l in &self.loads {
            let r = [
                l.position[0] - origin[0],
                l.position[1] - origin[1],
                l.position[2] - origin[2],
            ];
            let t = [
                (l.shear[0] - l.pressure * l.normal[0]) * l.area,
                (l.shear[1] - l.pressure * l.normal[1]) * l.area,
                (l.shear[2] - l.pressure * l.normal[2]) * l.area,
            ];
            m[0] += r[1] * t[2] - r[2] * t[1];
            m[1] += r[2] * t[0] - r[0] * t[2];
            m[2] += r[0] * t[1] - r[1] * t[0];
        }
        m
    }

    /// Every wall integral, over **this rank's** stations, in one pass.
    ///
    /// `n_ranks` is set to `1`: this is a local total and says so. Use
    /// [`gather_surface_totals`] for the global one.
    pub fn totals(&self, origin: Vec3) -> SurfaceTotals {
        let mut t = SurfaceTotals {
            origin,
            n_stations: self.loads.len(),
            n_missed: self.n_missed,
            n_heat: 0,
            area: 0.0,
            pressure_force: [0.0; 3],
            viscous_force: [0.0; 3],
            moment: [0.0; 3],
            heat_load: 0.0,
            peak_shear: 0.0,
            shear_impulse: 0.0,
            n_ranks: 1,
        };
        for l in &self.loads {
            t.area += l.area;
            for d in 0..3 {
                t.pressure_force[d] -= l.pressure * l.normal[d] * l.area;
                t.viscous_force[d] += l.shear[d] * l.area;
            }
            t.shear_impulse += l.shear_magnitude * l.area;
            if l.shear_magnitude > t.peak_shear {
                t.peak_shear = l.shear_magnitude;
            }
            if let Some(q) = l.heat_flux {
                t.heat_load += q * l.area;
                t.n_heat += 1;
            }
        }
        t.moment = self.moment(origin);
        t
    }

    /// Put the stations in a canonical, rank-count-independent order:
    /// `(patch, z, y, x)` ascending, compared with [`f64::total_cmp`] so the
    /// order is total even with `-0.0` or a NaN coordinate present.
    ///
    /// This is what makes a gathered station list reproducible: the *set* is a
    /// partition of the wall and therefore rank-count independent, but the
    /// concatenation order is rank-major. Sorting turns the set back into a
    /// sequence, and a sum over that sequence is then bitwise reproducible
    /// whenever the per-station values are.
    pub fn sort_canonical(&mut self) {
        self.loads.sort_by(|a, b| {
            a.patch
                .cmp(&b.patch)
                .then(a.position[2].total_cmp(&b.position[2]))
                .then(a.position[1].total_cmp(&b.position[1]))
                .then(a.position[0].total_cmp(&b.position[0]))
        });
    }
}

// ─── Exactly-once station ownership ──────────────────────────────────────────

/// Flat index of the mesh cell that **owns** a wall station at `position` with
/// outward normal `normal`, or `None` if the station is outside this rank's
/// extent (interior **and** ghost band).
///
/// The returned cell may be a ghost — that is the point: a station in this
/// rank's ghost band is owned by the peer that owns the cell, and
/// [`FvMesh::is_local_cell`] on this index is exactly the question "is it mine?".
///
/// # The rule, and why it is a partition
///
/// Among the eight cells bracketing `position`, take the one whose centroid is
/// nearest, breaking a tie toward the cell further along `+normal` — i.e. toward
/// the **fluid**.
///
/// The tie-break is not a detail. A boundary-wall station sits exactly *on* the
/// wall face, equidistant from the first fluid cell's centre and from the ghost
/// cell's centre behind the wall (FIELD mirrors the ghost spacing from the first
/// interior spacing, so the two distances are bitwise equal). Without the
/// tie-break the owner of every wall station would be a cell outside the domain,
/// which is owned by nobody and would drop the whole wall.
///
/// Exactly-once holds because the rule is a function of `position` and `normal`
/// and the *global* grid alone: the local coordinate arrays are slices of the
/// same global edge arrays, so every rank that can see the point names the same
/// physical cell, and a cell is owned by exactly one rank.
///
/// Why nearest-centroid and not geometrically-containing: on a *stretched* mesh
/// the face between two cells is not at the midpoint of their centroids, so the
/// two differ for a point in that sliver. Exactly-once does not care, by the
/// argument above; all the difference costs is which rank reports a station
/// lying within half a cell of a seam.
pub fn owning_cell<M: StructuredMesh>(mesh: &M, position: Vec3, normal: Vec3) -> Option<usize> {
    let (lo, _) = mesh.locate(position)?;
    let mut best: Option<usize> = None;
    let mut best_key = (f64::INFINITY, f64::INFINITY);
    for di in 0..2 {
        for dj in 0..2 {
            for dk in 0..2 {
                let c = mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk);
                let x = mesh.cell_centroid(c);
                let r = [x[0] - position[0], x[1] - position[1], x[2] - position[2]];
                let d2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
                // Second key: −(centroid − position)·n̂, so the smaller key is
                // the cell further along the outward normal (into the fluid).
                let key = (d2, -(r[0] * normal[0] + r[1] * normal[1] + r[2] * normal[2]));
                let better = key
                    .0
                    .total_cmp(&best_key.0)
                    .then(key.1.total_cmp(&best_key.1))
                    .is_lt();
                if better {
                    best_key = key;
                    best = Some(c);
                }
            }
        }
    }
    best
}

/// Does this rank own `station`? See [`owning_cell`] for the rule.
///
/// `false` for a station outside this rank's extent, and for one in its ghost
/// band (whose owner is the peer).
pub fn station_is_owned<M: StructuredMesh>(mesh: &M, station: &WallStation) -> bool {
    match owning_cell(mesh, station.position, station.normal) {
        Some(c) => mesh.is_local_cell(c),
        None => false,
    }
}

/// Filter a replicated station list down to the stations this rank owns, so that
/// the union over ranks is the original list with nothing duplicated and nothing
/// lost.
///
/// This is the call an **immersed**-wall case needs:
/// [`stations_from_markers`](crate::stations_from_markers) turns `field_efvm_ibm`'s
/// analytic marker list into stations, and every rank holds that whole list.
/// Gathering it unfiltered would multiply the body's force by the rank count.
///
/// A domain-boundary wall built by
/// [`stations_from_boundary`](crate::stations_from_boundary) is already
/// exactly-once by construction and does **not** need this — passing it through
/// is harmless but costs a `locate` per station.
///
/// Returns the filtered stations and `n_outside_extent`: how many of the input
/// stations lie outside this rank's interior-plus-ghost extent entirely.
///
/// **`n_outside_extent` is not a fault count.** On `k` ranks most of a
/// replicated list is outside any one rank's extent, so it is large and
/// correct. It is reported because it is the only local signal distinguishing
/// "another rank has it" from "nobody has it", and the fault it helps diagnose
/// is global: the test to run is `Σ_ranks kept == n_input`, which is what
/// `examples/bench_surface_loads_ranks` gates.
pub fn stations_owned_by_rank<M: StructuredMesh>(
    mesh: &M,
    stations: &WallStations,
) -> (WallStations, usize) {
    let mut kept = Vec::with_capacity(stations.len());
    let mut outside = 0usize;
    for s in &stations.stations {
        match owning_cell(mesh, s.position, s.normal) {
            Some(c) => {
                if mesh.is_local_cell(c) {
                    kept.push(*s);
                }
            }
            None => outside += 1,
        }
    }
    (WallStations::new(kept), outside)
}

/// How many stations sit on a mesh cell that also touches a **cross-rank seam**.
///
/// This is the non-vacuity instrument for a rank-invariance gate: a ladder that
/// decomposed the domain somewhere the wall is not would pass no matter how the
/// gather were written. A count `> 0` proves the wall really is cut.
///
/// A seam cell is one with a face that is not a physical-boundary face
/// (`patch == None`) whose other side is not an owned cell — i.e. a halo face.
/// That is FIELD's own definition of a subdomain interface, so the count is `0`
/// on one rank by construction and the test can assert both directions.
pub fn seam_adjacent_stations<M: StructuredMesh>(mesh: &M, stations: &WallStations) -> usize {
    let mut seam = vec![false; mesh.n_cells_total()];
    mesh.for_each_face(&mut |f| {
        if f.patch.is_none() && !mesh.is_local_cell(f.other) {
            seam[f.owner] = true;
        }
    });
    stations
        .stations
        .iter()
        .filter(|s| owning_cell(mesh, s.position, s.normal).is_some_and(|c| seam[c]))
        .count()
}

// ─── The reductions ──────────────────────────────────────────────────────────

/// Reduce the wall integrals across the communicator; every rank gets the same
/// global [`SurfaceTotals`].
///
/// `loads` must already be exactly-once across ranks — that is what
/// [`stations_from_boundary`](crate::stations_from_boundary) and
/// [`stations_owned_by_rank`] are for. A rank holding no wall contributes zeros
/// and does not need a special case.
///
/// Serial (`comm.size() == 1`) returns the local total **bitwise**, with no
/// collective call, so a non-MPI build pays nothing and a 1-rank MPI run is the
/// serial reference exactly.
pub fn gather_surface_totals(
    loads: &SurfaceLoads,
    origin: Vec3,
    comm: &dyn CommBackend,
) -> SurfaceTotals {
    let mut t = loads.totals(origin);
    if comm.size() <= 1 {
        return t;
    }
    t.n_ranks = comm.size();
    t.area = comm.all_reduce_sum_f64(t.area);
    for d in 0..3 {
        t.pressure_force[d] = comm.all_reduce_sum_f64(t.pressure_force[d]);
        t.viscous_force[d] = comm.all_reduce_sum_f64(t.viscous_force[d]);
        t.moment[d] = comm.all_reduce_sum_f64(t.moment[d]);
    }
    t.heat_load = comm.all_reduce_sum_f64(t.heat_load);
    t.shear_impulse = comm.all_reduce_sum_f64(t.shear_impulse);
    // Counts go through the f64 sum the backend exposes. Exact: these are far
    // below 2^53, and a station count that was not would not fit in the mesh.
    t.n_stations = comm.all_reduce_sum_f64(t.n_stations as f64) as usize;
    t.n_missed = comm.all_reduce_sum_f64(t.n_missed as f64) as usize;
    t.n_heat = comm.all_reduce_sum_f64(t.n_heat as f64) as usize;
    // Max via −min(−x): the backend exposes sum and min only.
    t.peak_shear = -comm.all_reduce_min_f64(-t.peak_shear);
    t
}

/// Number of `f64` slots one [`SurfaceLoad`] occupies on the wire.
const WIRE: usize = 20;

fn pack(l: &SurfaceLoad, out: &mut Vec<f64>) {
    out.push(l.patch as f64);
    out.extend_from_slice(&l.position);
    out.extend_from_slice(&l.normal);
    out.push(l.area);
    out.push(l.pressure);
    out.extend_from_slice(&l.shear);
    out.push(l.shear_magnitude);
    // An absent heat flux is a flag plus a don't-care, never a 0.0 that would
    // be indistinguishable from a measured zero — the same rule the CSV writer
    // follows.
    match l.heat_flux {
        Some(q) => {
            out.push(1.0);
            out.push(q);
        }
        None => {
            out.push(0.0);
            out.push(0.0);
        }
    }
    out.push(l.density);
    out.push(l.temperature);
    out.push(l.gas_speed);
    out.push(l.mu);
    out.push(l.n_samples as f64);
}

fn unpack(w: &[f64]) -> SurfaceLoad {
    SurfaceLoad {
        patch: w[0] as u32,
        position: [w[1], w[2], w[3]],
        normal: [w[4], w[5], w[6]],
        area: w[7],
        pressure: w[8],
        shear: [w[9], w[10], w[11]],
        shear_magnitude: w[12],
        heat_flux: (w[13] != 0.0).then_some(w[14]),
        density: w[15],
        temperature: w[16],
        gas_speed: w[17],
        mu: w[18],
        n_samples: w[19] as usize,
    }
}

/// Gather every rank's stations onto rank 0, in canonical order.
///
/// Returns `Some(global_loads)` on rank 0 and `None` elsewhere — the asymmetry
/// is the API saying which rank may write the hand-off CSV.
/// `n_missed` is summed across ranks, so the gathered record carries the global
/// miss count and not rank 0's.
///
/// The result is passed through [`SurfaceLoads::sort_canonical`], so the station
/// *sequence* does not depend on the rank count or on the order ranks reported
/// in. That is what makes a gathered integral bitwise comparable to the serial
/// one.
///
/// Serial returns a sorted clone with no collective call. Cost is one
/// point-to-point message per non-zero rank (`size − 1` messages, each
/// `20 × n_stations` doubles); this is a diagnostic hand-off, called at output
/// cadence, not per step.
pub fn gather_surface_loads(loads: &SurfaceLoads, comm: &dyn CommBackend) -> Option<SurfaceLoads> {
    if comm.size() <= 1 {
        let mut out = loads.clone();
        out.sort_canonical();
        return Some(out);
    }
    let mut buf = Vec::with_capacity(loads.loads.len() * WIRE + 1);
    // Slot 0 carries this rank's miss count, so the gather needs no second
    // collective for it.
    buf.push(loads.n_missed as f64);
    for l in &loads.loads {
        pack(l, &mut buf);
    }
    if comm.rank() != 0 {
        comm.send_f64(0, &buf);
        return None;
    }
    let mut out = SurfaceLoads { loads: Vec::new(), n_missed: 0 };
    let mut absorb = |w: &[f64]| {
        out.n_missed += w[0] as usize;
        let body = &w[1..];
        for chunk in body.chunks_exact(WIRE) {
            out.loads.push(unpack(chunk));
        }
    };
    absorb(&buf);
    for src in 1..comm.size() {
        let w = comm.recv_f64(src);
        absorb(&w);
    }
    out.sort_canonical();
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{probe_surface, ProbeConfig, SurfaceLoad};
    use field_efvm_eos::Viscosity;
    use field_efvm_state::PrimVar;
    use field_core::{BoundarySide, UniformMesh, UniformMeshConfig};
    use grass_mpi::SingleProcessComm;

    fn load(p: Vec3, n: Vec3, area: f64, pressure: f64, shear: Vec3, q: Option<f64>) -> SurfaceLoad {
        let mag = (shear[0] * shear[0] + shear[1] * shear[1] + shear[2] * shear[2]).sqrt();
        SurfaceLoad {
            patch: 2,
            position: p,
            normal: n,
            area,
            pressure,
            shear,
            shear_magnitude: mag,
            heat_flux: q,
            density: 1.2,
            temperature: 300.0,
            gas_speed: 10.0,
            mu: 1.8e-5,
            n_samples: 1,
        }
    }

    fn three() -> SurfaceLoads {
        SurfaceLoads {
            loads: vec![
                load([0.5, 0.0, 0.0], [0.0, 1.0, 0.0], 0.25, 1e5, [3.0, 0.0, 0.0], Some(100.0)),
                load([1.5, 0.0, 0.0], [0.0, 1.0, 0.0], 0.25, 2e5, [0.0, 0.0, 4.0], None),
                load([2.5, 0.0, 0.0], [0.0, 1.0, 0.0], 0.50, 3e5, [1.0, 0.0, 0.0], Some(-50.0)),
            ],
            n_missed: 1,
        }
    }

    #[test]
    fn totals_reproduce_the_individual_integrals() {
        let l = three();
        let t = l.totals([0.0; 3]);
        assert_eq!(t.n_stations, 3);
        assert_eq!(t.n_missed, 1);
        assert_eq!(t.n_heat, 2);
        assert_eq!(t.n_ranks, 1);
        assert_eq!(t.area, l.area());
        assert_eq!(t.pressure_force, l.pressure_force());
        assert_eq!(t.viscous_force, l.viscous_force());
        assert_eq!(t.heat_load, l.heat_load());
        assert_eq!(t.peak_shear, l.peak_shear());
        // mean_shear is Σ|τ|A / ΣA, the same as the method on SurfaceLoads.
        assert!((t.mean_shear() - l.mean_shear()).abs() < 1e-15 * l.mean_shear().abs());
    }

    #[test]
    fn moment_of_a_pure_pressure_patch_is_the_lever_arm_times_the_force() {
        // One station, n̂ = +y, so the traction is −p A ŷ at x = 2: the moment
        // about the origin is r × F = (2 x̂) × (−pA ŷ) = −2 p A ẑ.
        let l = SurfaceLoads {
            loads: vec![load([2.0, 0.0, 0.0], [0.0, 1.0, 0.0], 0.5, 1000.0, [0.0; 3], None)],
            n_missed: 0,
        };
        let m = l.moment([0.0; 3]);
        assert_eq!(m[0], 0.0);
        assert_eq!(m[1], 0.0);
        assert!((m[2] + 2.0 * 1000.0 * 0.5).abs() < 1e-9, "m_z = {}", m[2]);
        // Taken about the station itself the lever arm vanishes.
        let m0 = l.moment([2.0, 0.0, 0.0]);
        assert_eq!(m0, [0.0; 3]);
    }

    #[test]
    fn serial_gather_is_the_local_total_bitwise() {
        let comm = SingleProcessComm::new();
        let l = three();
        let local = l.totals([0.1, 0.2, 0.3]);
        let g = gather_surface_totals(&l, [0.1, 0.2, 0.3], &comm);
        assert_eq!(g, local, "serial gather must not perturb the local total");
    }

    #[test]
    fn round_trip_through_the_wire_format_is_exact() {
        let comm = SingleProcessComm::new();
        let l = three();
        let g = gather_surface_loads(&l, &comm).expect("rank 0");
        assert_eq!(g.loads.len(), 3);
        // The serial path does not go through pack/unpack, so exercise those
        // directly as well: that is the code a real gather runs.
        for s in &l.loads {
            let mut w = Vec::new();
            pack(s, &mut w);
            assert_eq!(w.len(), WIRE);
            assert_eq!(&unpack(&w), s, "pack/unpack must be the identity");
        }
        // Including the None heat flux, which must not come back as Some(0.0).
        assert_eq!(g.loads.iter().filter(|l| l.heat_flux.is_none()).count(), 1);
        assert_eq!(g.n_missed, 1);
    }

    #[test]
    fn sort_canonical_is_a_total_order_independent_of_input_order() {
        let mut a = three();
        let mut b = SurfaceLoads { loads: a.loads.clone(), n_missed: a.n_missed };
        b.loads.reverse();
        a.sort_canonical();
        b.sort_canonical();
        assert_eq!(a.loads, b.loads);
        // And the integral over the sorted sequence is then bitwise equal.
        assert_eq!(a.totals([0.0; 3]), b.totals([0.0; 3]));
    }

    fn mesh(nx: usize, ny: usize, decomp: [i32; 3], pos: [i32; 3]) -> UniformMesh {
        UniformMesh::from_config_decomposed(
            &UniformMeshConfig {
                nx,
                ny,
                nz: 1,
                ng: 2,
                bounds_lo: [0.0; 3],
                bounds_hi: [1.0, 1.0, 1.0 / nx as f64],
                x_edges: None,
                y_edges: None,
                z_edges: None,
            },
            decomp,
            pos,
        )
    }

    #[test]
    fn a_rank_that_does_not_touch_the_wall_builds_no_stations() {
        // Split the wall-normal axis in two: only pos[1] = 0 owns YLo.
        let lo = mesh(8, 8, [1, 2, 1], [0, 0, 0]);
        let hi = mesh(8, 8, [1, 2, 1], [0, 1, 0]);
        assert_eq!(crate::stations_from_boundary(&lo, BoundarySide::YLo).len(), 8);
        assert_eq!(
            crate::stations_from_boundary(&hi, BoundarySide::YLo).len(),
            0,
            "a rank whose subdomain does not reach y = 0 must not invent a wall \
             on its own interior seam"
        );
        // And symmetrically for the far side.
        assert_eq!(crate::stations_from_boundary(&lo, BoundarySide::YHi).len(), 0);
        assert_eq!(crate::stations_from_boundary(&hi, BoundarySide::YHi).len(), 8);
    }

    #[test]
    fn the_wall_is_partitioned_exactly_once_across_a_seam_that_cuts_it() {
        // Split along x, which the YLo wall lies in: each rank owns half of it,
        // and the union is the serial set exactly.
        let serial = crate::stations_from_boundary(&mesh(8, 8, [1, 1, 1], [0, 0, 0]), BoundarySide::YLo);
        let a = crate::stations_from_boundary(&mesh(8, 8, [2, 1, 1], [0, 0, 0]), BoundarySide::YLo);
        let b = crate::stations_from_boundary(&mesh(8, 8, [2, 1, 1], [1, 0, 0]), BoundarySide::YLo);
        assert_eq!(a.len() + b.len(), serial.len());
        assert_eq!((a.area() + b.area() - serial.area()).abs(), 0.0);
        let mut union: Vec<WallStation> = a.stations.iter().chain(&b.stations).copied().collect();
        let mut want = serial.stations.clone();
        let key = |s: &WallStation| (s.position[0].to_bits(), s.position[2].to_bits());
        union.sort_by_key(key);
        want.sort_by_key(key);
        assert_eq!(union, want, "the two halves must be the serial wall, bitwise");
    }

    #[test]
    fn seam_count_is_zero_on_one_rank_and_positive_when_the_wall_is_cut() {
        let one = mesh(8, 8, [1, 1, 1], [0, 0, 0]);
        let s1 = crate::stations_from_boundary(&one, BoundarySide::YLo);
        assert_eq!(seam_adjacent_stations(&one, &s1), 0);
        let half = mesh(8, 8, [2, 1, 1], [0, 0, 0]);
        let s2 = crate::stations_from_boundary(&half, BoundarySide::YLo);
        assert!(
            seam_adjacent_stations(&half, &s2) > 0,
            "splitting x must leave wall stations against the seam"
        );
    }

    #[test]
    fn replicated_marker_style_stations_are_filtered_to_exactly_one_rank() {
        // A list every rank holds in full — the immersed-wall case. Ownership
        // must partition it.
        let pts: Vec<Vec3> = (0..16).map(|i| [(i as f64 + 0.5) / 16.0, 0.03, 0.03]).collect();
        let all = WallStations::new(
            pts.iter().map(|p| WallStation::new(7, *p, [0.0, 1.0, 0.0], 1.0)).collect(),
        );
        let mut seen = vec![0usize; pts.len()];
        for px in 0..4 {
            let m = mesh(16, 16, [4, 1, 1], [px, 0, 0]);
            let (kept, outside) = stations_owned_by_rank(&m, &all);
            // `outside` is large and correct on 4 ranks: three quarters of a
            // replicated list is beyond any one rank's extent.
            assert!(outside + kept.len() <= pts.len());
            for k in &kept.stations {
                let i = pts.iter().position(|p| *p == k.position).unwrap();
                seen[i] += 1;
            }
        }
        assert!(seen.iter().all(|&c| c == 1), "every marker exactly once: {seen:?}");
    }

    #[test]
    fn a_station_outside_the_global_mesh_is_reported_outside_the_extent() {
        let m = mesh(8, 8, [1, 1, 1], [0, 0, 0]);
        let all = WallStations::new(vec![WallStation::new(
            0,
            [50.0, 50.0, 50.0],
            [0.0, 1.0, 0.0],
            1.0,
        )]);
        let (kept, outside) = stations_owned_by_rank(&m, &all);
        assert_eq!(kept.len(), 0);
        assert_eq!(outside, 1);
    }

    #[test]
    fn gathered_totals_equal_the_serial_total_on_a_decomposed_analytic_field() {
        // The whole point, in-process: build the wall on each of 4 notional
        // ranks, probe the same analytic field, sum the per-rank totals by hand
        // (which is what all_reduce does) and compare with the serial total.
        let visc = Viscosity::Constant(1.8e-5);
        let cfg = ProbeConfig::first_order(1.0 / 32.0, visc);
        let field = |p: Vec3| -> Option<PrimVar> {
            Some(PrimVar::new(1.2, 40.0 * p[1] * (1.0 + 0.3 * p[0]), 0.0, 0.0, 1e5 + 7.0 * p[0], 300.0))
        };
        let serial = {
            let m = mesh(16, 16, [1, 1, 1], [0, 0, 0]);
            let st = crate::stations_from_boundary(&m, BoundarySide::YLo);
            probe_surface(&st, &field, &cfg).totals([0.0; 3])
        };
        let mut parts = Vec::new();
        for px in 0..4 {
            let m = mesh(16, 16, [4, 1, 1], [px, 0, 0]);
            let st = crate::stations_from_boundary(&m, BoundarySide::YLo);
            parts.push(probe_surface(&st, &field, &cfg).totals([0.0; 3]));
        }
        let n: usize = parts.iter().map(|t| t.n_stations).sum();
        assert_eq!(n, serial.n_stations, "station count must be conserved");
        let area: f64 = parts.iter().map(|t| t.area).sum();
        assert!(
            (area - serial.area).abs() <= 8.0 * f64::EPSILON * serial.area,
            "area {area} vs {}",
            serial.area
        );
        for d in 0..3 {
            let f: f64 = parts.iter().map(|t| t.viscous_force[d]).sum();
            let want = serial.viscous_force[d];
            assert!(
                (f - want).abs() <= 8.0 * f64::EPSILON * want.abs().max(1e-300),
                "viscous_force[{d}] {f} vs {want}"
            );
            let mm: f64 = parts.iter().map(|t| t.moment[d]).sum();
            let wm = serial.moment[d];
            assert!(
                (mm - wm).abs() <= 8.0 * f64::EPSILON * wm.abs().max(1e-300),
                "moment[{d}] {mm} vs {wm}"
            );
        }
        // And no rank fabricated anything: each owns a quarter of the wall.
        for (px, t) in parts.iter().enumerate() {
            assert_eq!(t.n_stations, 4, "rank {px} holds {} stations", t.n_stations);
        }
    }
}
