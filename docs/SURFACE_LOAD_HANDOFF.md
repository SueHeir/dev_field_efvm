# The surface-load hand-off: CFD → DEM

**Status:** specification, version **1**. Producer: `cfd_surface` (this repo).
Intended consumer: a DEM coupler in `dev_couple_dem_cfd`, which this repo does
not touch and does not depend on.

This document exists so the coupler can be written against a contract rather
than against whatever `cfd_surface` happens to emit today. Everything below is
either enforced by a test in `cfd_surface` or gated by
`examples/bench_surface_loads`; where it is neither, it says so.

---

## 1. What the hand-off is

One record per **wall station** — a point on an impinged surface with the
surface element it represents. The record answers "what is the gas doing to the
wall *here*", and nothing else: there is no flow field in it, no mesh, and no
solver state.

That is deliberate, and it is what the plume–surface-interaction literature
asks for. Metzger, Lane & Immer 2008 (NTRS 20130012034) drive Roberts' erosion
theory from CFD surface shear and pressure; MSFC DIGGEM (Shurtz et al. 2023,
NTRS 20230015629) "uses the instantaneous shear stress on the surface mesh to
determine the required local displacement of the surface". Both consume exactly
this record.

### 1.1 The record

| field | symbol | units | meaning |
|---|---|---|---|
| `patch` | — | — | wall-patch id. `BoundarySide as u32` for a domain-boundary wall, `IbmMarker::body_id` for an immersed body. |
| `position` | **x** | m | station position **on the wall surface** (not a cell centre). |
| `normal` | **n̂** | — | unit normal, **out of the wall and into the fluid**. |
| `area` | A | m² | surface element represented. `Σ A` is the wetted area of the patch. |
| `pressure` | p_w | Pa | wall static pressure. |
| `shear` | **τ_w** | Pa | wall shear-stress **vector**, tangent to the wall, pointing along the fluid's motion over the wall — the traction the fluid exerts *on* the wall. |
| `shear_magnitude` | \|τ_w\| | Pa | the scalar an excess-shear erosion law consumes. |
| `heat_flux` | q_w | W/m² | **positive into the wall**. `None`/empty when the wall temperature is unknown. |
| `density` | ρ | kg/m³ | gas density at the nearest wall-normal sample. |
| `temperature` | T | K | gas temperature at the nearest sample. |
| `gas_speed` | \|u − u_wall\| | m/s | near-wall gas speed **relative to the wall**. |
| `mu` | μ | Pa·s | dynamic viscosity used to form `τ_w`. |
| `n_samples` | — | — | how many wall-normal samples were usable (see §4). |

`density`, `temperature`, `mu` and `gas_speed` are carried so the record is
**self-contained**: a drag closure or a Roberts-type law needs the local gas
state as well as the traction, and a consumer that had to re-open the flow
solution to get them would not be a post-processor.

### 1.2 Sign conventions, stated once

* `n̂` points **wall → fluid**. A consumer that wants the inward normal negates
  it; the producer never emits one.
* `τ_w` is the traction **on the wall**, so it points downstream — the direction
  grains are dragged. Force on the wall from one station is
  `(−p_w n̂ + τ_w) A`.
* `q_w > 0` means the gas is **heating** the wall.
* `heat_flux` is `None` (CSV: empty field), never `0.0`, when there is no known
  wall temperature. **A measurement and an absence of measurement must not look
  alike**, and an adiabatic-wall zero would be indistinguishable from a
  measured zero.

---

## 2. In-process hand-off (same app)

`cfd_surface::SurfaceLoads` is a GRASS resource, refreshed every `Output` phase
by `SurfaceLoadProbePlugin`. A coupler plugin reads it with
`Res<SurfaceLoads>`:

```rust
fn dem_coupling_system(loads: Res<SurfaceLoads>, /* ... */) {
    for l in &loads.loads {
        // l.shear_magnitude, l.pressure, l.position, l.area, ...
    }
}
```

Ordering: register the coupler **after** `SurfaceLoadProbePlugin`, because both
live in `MeshScheduleSet::Output` and systems within a set run in registration
order. Registered the other way round, the coupler sees the previous step's
loads — not wrong, but a step stale.

`SurfaceLoads` also offers the surface integrals a coupler usually wants
without re-deriving them: `area()`, `peak_shear()`, `mean_shear()`,
`pressure_force()`, `viscous_force()`, `heat_load()`, `moment(origin)` — and
`totals(origin)`, which is all of them in one pass as a `SurfaceTotals`.

**Every one of those is rank-local.** On more than one rank, call
`gather_surface_totals(&loads, origin, &*comm)` instead; see §5.3.

---

## 3. Out-of-process hand-off (CSV)

`cfd_surface::write_surface_loads_csv` / `read_surface_loads_csv`. Example
output is committed at `examples/bench_surface_loads/out/handoff_example.csv`.

```
# cfd_surface surface-load hand-off v1
# units: x,y,z,area=m,m2  p_w,tau_*=Pa  q_w=W/m2 (positive INTO the wall)  rho=kg/m3  T=K  gas_speed=m/s  mu=Pa.s
# n_stations=32 n_missed=0
patch,x,y,z,nx,ny,nz,area,p_w,tau_x,tau_y,tau_z,tau_mag,q_w,rho,T,gas_speed,mu,n_samples
2,9.3750000000e-5,0.0000000000e0,...
```

Three rules make this safe to depend on:

1. **Columns are addressed by name, never by position.** The header line names
   them and the reader resolves indices from it. Adding a column, or reordering
   them, cannot break a conforming reader — there is a test for exactly that
   (`reader_resolves_columns_by_name_not_position`).
2. **`#` lines are comments**, except that `n_missed=<n>` inside one is data
   (§4). A reader must skip any other `#` line it does not recognise.
3. **An absent `q_w` is an empty field**, not a zero.

Breaking changes bump `HANDOFF_VERSION` and the `v<N>` in the first line.
Additive changes (a new column) do not.

### 3.1 What the CSV does *not* carry

* **No topology.** Stations are points with areas, not a connected mesh. An
  integral over the surface is `Σ (value × area)` and needs nothing more; a
  consumer that wants gradients *along* the wall must build its own
  connectivity. (For a boundary-wall patch the station order is the mesh's
  in-plane `(a, b)` loop order, `b` fastest, so a structured consumer can
  reconstruct the grid — but that is an implementation detail, not part of this
  contract.)
* **No time.** One file is one instant. A time series is a sequence of files;
  the producer does not name them.
* **No MPI assembly.** On a decomposed run each rank's probe measures its own
  subdomain's stations. Gathering them is the caller's job and is **not yet
  implemented or tested** — see §5.

---

## 4. Missing data, and how to notice

A station the probe could not measure at all (every wall-normal sample off-rank,
inside another solid, or non-physical) produces **no record**, and increments
`SurfaceLoads::n_missed` (CSV: `n_missed=` in the header comment). A consumer
computing a total load **must check `n_missed == 0`**, or it is silently
integrating over a surface with holes in it.

A station measured with fewer samples than requested has `n_samples` below the
configured count, and its gradient fit has silently dropped to that lower order.
A consumer that cares about accuracy can filter on it.

---

## 5. Honest limits of this contract

1. **Laminar wall gradient, no wall model.** `τ_w = μ_w ∂u_t/∂n|₀` assumes the
   near-wall samples resolve the viscous sublayer. Under-resolved, the probe
   *under-reads* — it does not warn. `examples/bench_surface_loads` measures the
   error as a function of near-wall resolution on Hiemenz flow; read that before
   trusting a number from a coarse grid.
2. **More samples is not currently more accuracy, against this repo's solver.**
   The probe offers a `k`-sample fit whose formal order is `k`, and on an
   *exact* field it delivers it (`bench_surface_loads` §4.1: observed 1.0 and
   2.9 for `k = 1, 2`). Against the **solver's** field it does not: §4.3
   measures `k = 2` converging at 0.93 and carrying 4–7× the error of `k = 1`,
   with the gap widening under refinement. (Those are the re-measured values;
   the ladder was run twice and the conclusion survived the re-run unchanged
   while every digit of it moved — §4.3a.) Until that is diagnosed — it points
   at the near-wall viscous-momentum discretisation, not at the probe, but the
   benchmark cannot prove it — **a coupler should use `ProbeConfig::first_order`
   on solver output** and treat the higher-order configurations as verified for
   the fit, not for the pipeline. This paragraph is the one place a consumer
   would otherwise reasonably assume the opposite.
3. **Multi-rank: gathered, and gated — but you have to call the gather.**
   This item used to read "single-rank only, today". It no longer does.
   `cfd_surface` now has a cross-rank gather, and
   `examples/bench_surface_loads_ranks` gates it at 1, 2 and 4 ranks on a wall
   that crosses a subdomain seam.

   What changed, and what a consumer must know:

   * `SurfaceLoads` and **every method on it** (`area()`, `pressure_force()`,
     `viscous_force()`, `heat_load()`, `peak_shear()`, `mean_shear()`,
     `moment(origin)`) is **rank-local**, and still is. Reading
     `loads.viscous_force()` from a decomposed run gives that rank's share of
     the drag — which is what the defect was, because nothing said so.
   * The global integrals come from `gather_surface_totals(&loads, origin,
     comm)`, which returns the same `SurfaceTotals` (area, pressure force,
     viscous force, moment about `origin`, heat load, counts, peak and
     area-weighted mean shear) on every rank. `SurfaceTotals::n_ranks` records
     how many ranks were reduced over, so a written record says on its face
     whether it was gathered.
   * The global **station set** comes from `gather_surface_loads(&loads, comm)`,
     which returns `Some(..)` on rank 0 and `None` elsewhere — the asymmetry is
     the API telling you which rank may write the CSV of §3. The result is in a
     canonical order that does not depend on the rank count.
   * `stations_from_boundary` is now rank-aware: a rank whose subdomain does not
     reach that side of the domain gets **no** stations. It previously indexed
     the local subdomain extent and so manufactured a full station plane on an
     interior seam, which is worse than a partial integral — it was fabricated
     wall in the middle of the fluid. If you built your own station list by
     indexing a mesh, check it for the same mistake.
   * For an **immersed** wall the marker list is replicated on every rank, so
     gathering it unfiltered multiplies the body's force by the rank count. Pass
     it through `stations_owned_by_rank(&mesh, &stations)` first; a
     boundary-wall list from `stations_from_boundary` is already exactly-once
     and does not need it.
   * **Determinism, precisely.** `gather_surface_loads` + `sort_canonical` +
     re-integration is bitwise rank-invariant whenever the per-station loads
     are, and the benchmark's `exact` arm measures exactly that: 0 ulp at 2 and
     4 ranks against the serial run. `gather_surface_totals` goes through
     `MPI_Allreduce` and so agrees to round-off, not bitwise. Against a
     **solver** field neither can be bitwise, because the viscous operator's
     one-sided tangential gradient at a subdomain edge is itself not bitwise
     rank-invariant (`examples/bench_viscous_periodic_shear`); the benchmark's
     `cfd` arm records that deviation as a diagnostic rather than pretending to
     a band for it.
4. **No ejecta, no particle-size distribution.** The hand-off is the *surface
   load*. `cfd_erosion` turns it into a mass flux and a recession rate; neither
   crate models what the liberated grains then do — that is the DEM side's job,
   and Metzger 2008's size-distribution integral and ejection-angle model are
   not implemented anywhere in this repo.
5. **One-way.** Nothing here moves the wall or feeds back on the flow, so it
   inherits DIGGEM's own stated limitation to "cases which are loosely coupled
   (very shallow craters)". Two-way coupling needs a deforming wall, which is a
   coupler concern, not a probe concern.
6. **`gas_speed` is the near-wall gas speed, which is not obviously Roberts'
   `u`.** Roberts' balance uses "the gas velocity" without saying where it is
   measured; the near-wall value is the defensible CFD reading and is what
   `cfd_erosion::erode` uses, but `erode_with` exists precisely so a coupler can
   choose differently (a jet-exit or boundary-layer-edge velocity) and say so.

---

## 6. Worked consumer sketch

```rust
use cfd_erosion::{erode, ErosionLaw, Regolith, CraterDepth};
use cfd_surface::read_surface_loads_csv;

let loads = read_surface_loads_csv("loads.csv")?;
assert_eq!(loads.n_missed, 0, "surface has unmeasured holes");

// Calibration constants are REQUIRED inputs: neither NASA source publishes them.
let law = ErosionLaw::DiggemPowerLaw { c: C_CAL, n: N_CAL, tau_threshold: TAU0_CAL };
let field = erode(&loads, &law, &Regolith::new(1500.0));

let mut crater = CraterDepth::new(&field);
crater.accumulate(&field, dt);
// field.mass_flux[i] kg/(m²·s) and field.regression_rate[i] m/s are
// index-parallel to loads.loads, so `loads.loads[i].position` locates them.
```
