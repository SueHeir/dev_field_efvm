# dev_field_efvm

> **Development-stage CFD tier. Not peer-reviewed.**
>
> This repository is a readable, inspectable proof that a compressible finite-volume
> CFD physics layer can ride the FIELD mesh substrate on GRASS. It is useful as a
> place to learn, test, and extend the stack. It is not a production CFD package,
> not a peer-reviewed solver, and not a source of benchmark claims beyond the
> checked cases below.

`dev_field_efvm` is the Eulerian finite-volume CFD physics tier in the GRASS
ecosystem. FIELD owns the mesh, field storage, registry, and halo exchange;
this repo owns the CFD state, equation of state, Riemann fluxes, boundary
conditions, explicit time integration, viscous terms, output, and immersed-boundary
physics.

```text
GRASS            App, plugins, scheduler, coupling, MPI
  FIELD          mesh substrate: FvMesh, FieldData, FieldRegistry, halo exchange
    dev_field_efvm  CFD physics: ConsVar, EOS, fluxes, BCs, RK, viscosity, IBM
```

The intended path is Rust first: read a small example, wire the plugins you need,
and write the missing physics as systems. Declarative TOML cases exist for some
examples, but they are a convenience layer over the Rust code, not the main model
of use.

## From a CFD App to a coupled CFD participant

The CFD code stays an ordinary GRASS App: FIELD resources hold the mesh and
fields, and CFD plugins schedule fluxes, boundaries, and integration. A coupling
repo mounts that App beside another solver and owns the exchange systems; this
repo does not acquire a particle dependency or contain DEM/SPH knowledge.

See the complete solver construction in the DEM-CFD lesson's
[`setup.rs`](https://github.com/SueHeir/dev_couple_dem_cfd/blob/main/examples/hello_dem_cfd/setup.rs)
and the coupling-only composition in
[`main.rs`](https://github.com/SueHeir/dev_couple_dem_cfd/blob/main/examples/hello_dem_cfd/main.rs).
For split MPI, the same binary is assigned a CFD role by TOML and FIELD's
partition directory maps positions to CFD owners; the runnable 3+2 test is
[`routed_3x2.rs`](https://github.com/SueHeir/dev_couple_dem_cfd/blob/main/crates/dem_cfd/tests/routed_3x2.rs).

## What Is Here

- Compressible Euler/Navier-Stokes finite-volume pieces on FIELD.
- Ideal-gas thermodynamics and transport helpers.
- Rusanov, HLLC, and MUSCL reconstruction support.
- Explicit Euler / SSP-RK3 stepping through FIELD schedule phases.
- Sharp-interface ghost-cell immersed-boundary machinery for analytic bodies.
- Top-level validation examples under `examples/<case>/`.

The crate split mirrors the physics responsibilities:

| crate | role |
|---|---|
| `cfd_state` | conserved and primitive CFD state (`ConsVar`, `PrimVar`) |
| `cfd_eos` | equation of state and transport helpers |
| `cfd_riemann` | inviscid numerical fluxes |
| `cfd_boundary` | boundary-condition traits and registry |
| `cfd_solver` | flux assembly, CFL, RK integration, MUSCL, viscous terms |
| `cfd_ibm` | ghost-cell immersed boundary and marker loads |
| `cfd_output` | CFD-specific VTK fields |
| `test_cfd` | top-level bundle and p4est-oriented tests |

## Validated Cases

These are the cases that currently deserve to be called validation, with their
limits attached.

**Isentropic vortex order of accuracy.** The solver advects the smooth Shu
isentropic vortex, compares density against the exact translated solution, and
fits the mesh-refinement order. The first-order HLLC/Godunov path is pinned by
`crates/cfd_solver/tests/isentropic_vortex_convergence.rs`; the MUSCL path is
pinned by `crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs` and
requires a fitted order of at least 1.8. The runnable TOML example is
`examples/isentropic_vortex/config.toml`.

**Immersed-boundary cylinder drag.** The ghost-cell IBM runs the Schaefer-Turek
DFG 2D-1 flow-around-a-cylinder benchmark at `Re = 20`, using the marker-integrated
drag coefficient against `Cd = 5.5795`. The case gates on drag accuracy, a flat
steady plateau, and lift. The case lives in
`examples/cylinder_drag_validation/` with the declarative input
`examples/cylinder_drag_validation/config.toml`.

Both cases are intentionally narrow. The vortex is a smooth manufactured-style
Euler check, not a turbulence or shock validation. The cylinder is one steady,
low-Re, 2-D immersed-boundary drag check with a first-order staircase/ghost-cell
geometry error; it does not prove moving-body FSI, high-Re shedding, wall-modeling,
or general industrial IBM accuracy.

## How To Run The Checks

From a fresh clone of this repo — FIELD and GRASS come from git, so no sibling
checkouts are needed (see "Pinning FIELD And GRASS" below):

```bash
source ~/projects/.build-env
cargo test -p cfd_solver --test isentropic_vortex_convergence -- --nocapture
cargo test -p cfd_solver --test isentropic_vortex_muscl_convergence -- --nocapture
cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- \
  examples/cylinder_drag_validation/config.toml
```

The cylinder case is intentionally heavier than a unit test because it waits for
the drag to plateau; a transient pass-through value is not accepted as validation.

### What CI gates

`.github/workflows/ci.yml` builds and tests the **whole workspace**, not a
hand-listed subset of crates: the root `dev_field_efvm` package (and therefore
every validation example binary) plus all eight crates, including
`crates/test_cfd`. It does so twice: once with the serial comm backend, and once
with `--features dev_field_efvm/mpi_backend,test_cfd/mpi_backend`, which
switches on the real MPI backend and the p4est forest mesh. Both package
features have to be named: the root `mpi_backend` does **not** turn on
`test_cfd`'s, and without `test_cfd/mpi_backend` the five p4est AMR tests
(`p4est_cutcell`, `p4est_euler`, `p4est_isentropic_vortex_order`, `p4est_muscl`,
`p4est_regrid`) are never built. A following CI step names those five test
targets explicitly, so if the feature wiring ever drifts they fail loudly
instead of being silently skipped.

CI gets p4est from Ubuntu's `libp4est-dev` (2.3.6, built with MPI) and points the
`field_p4est` build script at it with `P4EST_PREFIX=/usr`. To reproduce that pass
locally on Debian/Ubuntu:

```bash
sudo apt-get install -y libopenmpi-dev openmpi-bin libp4est-dev
export P4EST_PREFIX=/usr
cargo build --workspace --all-targets \
  --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend
cargo test --workspace \
  --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend
```

The MPI/p4est pass needs a p4est install, so it is Linux-only here; the serial
pass needs nothing beyond OpenMPI and covers the whole workspace on macOS too.

## Pinning FIELD And GRASS

`Cargo.toml` takes `field_*` and `grass_*` from their **git** repositories, and
`Cargo.lock` pins the exact commits. A fresh clone therefore builds with no
sibling checkouts, and the build is reproducible.

**The one invariant: exactly one copy of GRASS, and one of FIELD, in the graph.**
FIELD depends on GRASS by the same git URL this workspace uses, so cargo unifies
them into a single `grass_scheduler` / `grass_mpi` / `grass_derive`. Break that
and the derived `ScheduleSet` enums and the `CommBackend` trait come from two
different crates that happen to share a name, and nothing type-checks:

```text
error[E0308]: mismatched types
  --> crates/cfd_solver/src/lib.rs:79:55
   |   halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);
   |                                                      ^^^^^^^^
   |   expected trait `grass_mpi::CommBackend`, found trait `CommBackend`
note: there are multiple different versions of crate `grass_mpi` in the
      dependency graph
```

Measured 2026-12-05: **28** such errors — 15 in `crates/cfd_solver/src/lib.rs`,
7 in `crates/cfd_ibm/src/lib.rs`, 3 in `crates/cfd_ibm/src/sphere.rs`, 3 in
`crates/cfd_boundary/src/lib.rs`. The usual way to cause it is to `[patch]`
`field_*` to a sibling path checkout of FIELD whose *own* GRASS dependencies are
path deps (FIELD used to be written that way, and a stale local clone still is):
FIELD then resolves GRASS through a path source while this workspace resolves it
through the git source, and cargo keeps both. **It reads like a FIELD API break
and is not one** — no `MeshScheduleSet` variant or `add_update_system` signature
changed. CI asserts the invariant directly ("Assert exactly one GRASS and one
FIELD in the dependency graph") so a future reader does not have to re-diagnose
it.

If you need to develop against a local FIELD or GRASS, do it with a `[patch]` in
a git-ignored `.cargo/config.toml`, and patch **both** repos to paths so the
invariant still holds:

```toml
[patch."https://github.com/SueHeir/field.git"]
field_core  = { path = "../field/crates/field_core" }
field_amr   = { path = "../field/crates/field_amr" }
field_p4est = { path = "../field/crates/field_p4est" }

[patch."https://github.com/SueHeir/grass.git"]
grass_app       = { path = "../grass/crates/grass_app" }
grass_scheduler = { path = "../grass/crates/grass_scheduler" }
grass_derive    = { path = "../grass/crates/grass_derive" }
grass_mpi       = { path = "../grass/crates/grass_mpi" }
grass_io        = { path = "../grass/crates/grass_io" }
```

### Moving the pins forward

The two pins move **together**. `cargo update -p field_core` on its own fails —
FIELD and this workspace share the GRASS git source, so a lone FIELD bump cannot
re-resolve GRASS and cargo reports `failed to select a version for the
requirement grass_io = "*" (locked to 0.1.0)`. Bump everything in one go and
commit the resolved lock:

```bash
cargo update -p field_core -p field_amr -p field_p4est \
             -p grass_app -p grass_scheduler -p grass_mpi -p grass_io
```

The nightly CI run does exactly that on a throwaway copy of the lock, so drift
between this repo and FIELD/GRASS `main` is reported within a day instead of
being discovered the next time someone bumps the pin.

## What Is Not Proven Yet

- No peer review, no independent production-code comparison suite, and no claim
  of general CFD fidelity.
- The Sod shock-tube examples are **DEMO (not a validation)** cases: they exercise
  the end-to-end FIELD/CFD path and VTK output, but do not compare against an exact
  Riemann solution or print a PASS/FAIL verdict.
- AMR/p4est support exists in older tests and examples, but the default validation
  story above is the uniform FIELD path.
- The current validated IBM drag story is a stationary analytic cylinder at one
  steady Reynolds number, not a complete FSI solver.
- DEM-CFD and SPH-CFD seams live in dedicated `dev_couple_*` repositories.
- Most examples are written to expose the mechanism plainly. Expect to read and
  change Rust, not only edit input files.

## More Documentation

- [docs/README.md](docs/README.md) indexes reference material.
- [docs/reference/conserved-variables.md](docs/reference/conserved-variables.md)
  explains the conserved state vector and how it moves through FIELD.
- [PLAN-dev_field_efvm.md](PLAN-dev_field_efvm.md) records the design plan and
  stack placement.
- [DISCLAIMER.md](DISCLAIMER.md) gives the broader ecosystem disclaimer.
