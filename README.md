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
- Top-level validation examples under `examples/<case>/`, each owning its own
  gate declaration, ignore rules and index row ([CONTRIBUTING.md](CONTRIBUTING.md)).

The crate split mirrors the physics responsibilities:

| crate | role |
|---|---|
| `cfd_state` | conserved and primitive CFD state (`ConsVar`, `PrimVar`) |
| `cfd_eos` | equation of state and transport helpers |
| `cfd_riemann` | inviscid numerical fluxes |
| `cfd_boundary` | boundary-condition traits and registry |
| `cfd_solver` | flux assembly, CFL, RK integration, MUSCL, viscous terms, the opt-in per-step positivity tripwire |
| `cfd_ibm` | ghost-cell immersed boundary and marker loads |
| `cfd_output` | CFD-specific VTK fields, and the steady-state density-residual probe |
| `cfd_diag` | shock/contact/front locators, with their measured sub-cell noise floor ([README](crates/cfd_diag/README.md)) |
| `test_cfd` | top-level bundle and p4est-oriented tests |

## Validated Cases

These are the cases that currently deserve to be called validation, with their
limits attached. The declarative source of truth is **per bench**: each gate is
declared in a fragment owned by the directory it lives in —
`examples/<case>/manifest.toml` for an example or benchmark,
`crates/<crate>/manifest.toml` for a crate's own tests — carrying the reference,
pass band, last measured value and known weakness for that entry.
[`validation/manifest.toml`](validation/manifest.toml) holds the rules (the
entry kinds, the `smoke`/`full` split, the membership boundary) and no entries.
[`validation/collect.py`](validation/collect.py) collects the fragments;
[`examples/VALIDATION.md`](examples/VALIDATION.md) is the index it generates;
[`validation/run.sh`](validation/run.sh) runs the plan it produces.

Adding a benchmark therefore touches only `examples/bench_<name>/` — see
[CONTRIBUTING.md](CONTRIBUTING.md). Nothing is appended to a shared registry:
not the root `Cargo.toml` (`autoexamples = true` discovers
`examples/<dir>/main.rs` as the example target `<dir>`), not `run.sh` (it runs
the collected plan), not the index (it is generated), not `.gitignore` (the root
rules are generic; per-bench rules live in the bench's own file). That is a
throughput fix with a date on it: four approved benchmark PRs were thrown back
in ten minutes on 2026-12-05 because every bench appended to the same five
files.

Verification of the test machinery itself — rather than of the physics — is in
[`examples/VERIFICATION.md`](examples/VERIFICATION.md). That file is prose about
the harness (MPI thread safety in libtest, gate reproducibility, where each
number was measured), not a per-bench index, so it is written by hand and a new
benchmark does not append a row to it.

Following DIRT's split, an entry is a **validation** only if it compares against
something this repo did not produce; a check that only compares the code to
itself is a **verification**; an example that compares against nothing and
prints no verdict is a **demo** and may not be cited as validation.

**Validations — against an independent reference.**

| case | reference | mode |
|---|---|---|
| `isentropic_vortex_convergence` (cfd_solver test) | exact Shu vortex, first-order HLLC/Godunov path | smoke |
| `isentropic_vortex_muscl_convergence` (cfd_solver test) | exact Shu vortex, MUSCL path (order >= 1.8) | smoke |
| `poiseuille_channel_validation` (cfd_solver test) | analytic plane-Poiseuille profile | smoke |
| `sod_exact_convergence` (cfd_solver test) | exact Riemann solution (Sod 1978; Toro Ch. 4), with a wrong-gamma negative control | smoke |
| [`periodic_advected_pulse`](examples/periodic_advected_pulse/) | exact Euler contact wave through the periodic boundary, plus a mass-drift gate | smoke |
| [`poisson_mms`](examples/poisson_mms/) | manufactured solution for FIELD's global Poisson solve | smoke |
| [`sphere_drag_resolved`](examples/sphere_drag_resolved/) | exact sphere volume and Archimedes buoyancy through the cut-cell IBM | smoke |
| [`isentropic_vortex`](examples/isentropic_vortex/) | the same exact Shu vortex through the declarative TOML path | full |
| `p4est_isentropic_vortex_order` (test_cfd test) | exact Shu vortex on a statically refined p4est forest | full, needs p4est |
| [`bench_cfl_consistency`](examples/bench_cfl_consistency/) | exact Shu vortex on a uniform **and** a forest mesh at matched CFL, with the stability condition cited to Langseth & LeVeque (2000) Eq. (60)/(64) | full, needs p4est |
| [`cylinder_drag_validation`](examples/cylinder_drag_validation/) | Schaefer-Turek DFG 2D-1, `Cd = 5.5795` at `Re = 20` | full |
| [`sphere_drag_validation`](examples/sphere_drag_validation/) | Schiller-Naumann `Cd = 2.6095` at `Re = 20` | full |
| [`dkt_sedimentation`](examples/dkt_sedimentation/) | qualitative drafting-kissing-tumbling phase sequence | full |

**Verifications — real gates, but only against this code itself.** These exit
non-zero on failure and are worth running, but they are not evidence of physical
fidelity: [`restart_determinism`](examples/restart_determinism/) (bitwise
checkpoint replay and a rank-count-invariant digest) and
[`p4est_multirank`](examples/p4est_multirank/) (cross-rank p4est ghost exchange,
exactly-preserved uniform flow, global mass conservation, closed coarse/fine
seam). Both need `--features mpi_backend`, an MPI launcher, and a p4est install.
A third, [`bench_cfl_consistency`](examples/bench_cfl_consistency/), pins the two
CFL code paths to the same `dt` on the same mesh (it needs p4est, but not an MPI
launcher) — it is the same binary as the validation of the same name above, so
`run.sh` invokes it once and reads both verdicts from that one run.

[`bench_verification`](examples/bench_verification/) adds the three
exact-invariant gates the rest of the suite rests on — free-stream preservation
over 1000 steps on the uniform mesh and across p4est 2:1 refinement jumps,
discrete conservation of mass/momentum/energy in a closed box for HLLC, Rusanov
and MUSCL, and rank-count invariance of the isentropic vortex at 1/2/4 ranks —
written up with evidence tier, pass band and weakness per entry in
[`examples/VERIFICATION.md`](examples/VERIFICATION.md). Its first two gates are
`smoke` and need neither MPI nor p4est.

**Demos — not validations.** [`sod_shock_tube`](examples/sod_shock_tube/) and
[`config_driven`](examples/config_driven/) run the end-to-end path and write
VTK, but compare against nothing and print no verdict.

Two caveats deserve spelling out. The vortex gates are smooth
manufactured-style Euler checks, not turbulence validation; the shock regime is
gated separately by `sod_exact_convergence`. The cylinder and sphere are single
steady, low-Re immersed-boundary drag points with a first-order
staircase/ghost-cell geometry error; they do not prove moving-body FSI, high-Re
shedding, wall modelling, or general industrial IBM accuracy.

## How To Run The Checks

From a fresh clone of this repo — FIELD and GRASS come from git, so no sibling
checkouts are needed (see "Pinning FIELD And GRASS" below):

```bash
source ~/projects/.build-env
validation/run.sh            # smoke: the fast gates, every push/PR
validation/run.sh full       # adds the heavy, MPI and p4est gates

python3 validation/collect.py plan full   # exactly what that will run, in order
python3 validation/collect.py check       # fragments valid + index up to date
```

`run.sh` contains no list of gates: it executes the plan `collect.py` builds
from the per-bench fragments, so a new gate appears in the set with no edit to
the script. A single example binary runs as

```bash
cargo run --release -p dev_field_efvm --example <name> -- <args>
```

(`--example`, not `--bin`: these targets moved from `[[bin]]` to cargo example
targets on 2026-12-05 so that adding one needs no manifest edit. The built
artefact is `target/release/examples/<name>`.)

`full` additionally needs an MPI launcher and a p4est install (`P4EST_PREFIX`
pointing at a directory with `include/` and `lib/`). When either is missing,
`run.sh` prints `SKIPPED <gate> (<reason>)` for each affected gate and withholds
the "ALL VALIDATIONS PASSED" wording — a skip is never reported as a pass. CI
does provision both (`libopenmpi-dev openmpi-bin libp4est-dev`,
`P4EST_PREFIX=/usr`) and runs `run.sh smoke` on every push and PR and
`run.sh full` on the nightly schedule, so the p4est and MPI gates are covered
there; the skip path is for developer boxes without p4est.

The cylinder, sphere and DKT cases are intentionally heavier than a unit test
because they wait for a plateau or a full settling transient; a transient
pass-through value is not accepted as validation.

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
changed. CI asserts the invariant directly, once per feature set
("Assert exactly one GRASS and one FIELD (serial graph)" and "(mpi_backend
graph)", driven by `ci/assert-single-copy.py`), so a future reader does not have
to re-diagnose it.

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

(`grass_multi` needs no entry even though it is in the graph: it is a workspace
member of the patched GRASS checkout, so it resolves from the path source along
with the rest. Verified 2026-12-05 — the recipe above gives a single-copy graph.)

### The Two Sibling Layouts

The trap in that recipe is that `../field` and `../grass` mean *whatever those
checkouts happen to contain*, and FIELD has had **two different layouts** for its
own GRASS dependency. FIELD `origin/main` (`8732e02`) takes GRASS by **git URL**,
the same URL this workspace uses, so patching `field_*` to such a checkout keeps
the graph single-copy. Older FIELD took GRASS by **path dep** (`../grass/crates/...`),
and a checkout at that vintage resolves GRASS through its own sibling directory
instead — which is the duplicate-GRASS graph and the E0308 wall above. This is not
hypothetical: on this box the shared checkout `~/projects/field` was still at
`0d20256` with path-dep GRASS on 2026-12-05, while `~/projects/field`'s own
`origin/main` had already moved to the git-URL layout, and `~/projects/grass` was
sitting on a feature branch rather than `main`. So before trusting a `[patch]`,
check what the sibling actually is — `git -C ../field rev-parse HEAD` and
`grep grass ../field/Cargo.toml` — and then let CI's single-copy assertion
(below) confirm the graph rather than assuming it.

You can run that same assertion locally against your patched graph, which is the
point of checking `cargo metadata` instead of the committed lock:

```bash
cargo metadata --format-version 1 | python3 -I ci/assert-single-copy.py "my graph"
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
- The Sod shock-tube *examples* (`sod_shock_tube`, `config_driven`) are
  **DEMO (not a validation)** cases: they exercise the end-to-end FIELD/CFD path
  and VTK output, but do not compare against an exact Riemann solution or print a
  PASS/FAIL verdict. The exact-Riemann gate for that initial state is the cargo
  test `crates/cfd_solver/tests/sod_exact_convergence.rs`, which IS in the
  validation set — cite that, not the examples.
- The p4est/AMR path now has three gates of its own — an exact-vortex order check
  (`p4est_isentropic_vortex_order`), a cross-rank ghost-exchange verification
  (`p4est_multirank`), and the CFL-consistency pair
  (`bench_cfl_consistency`) — but all are `full`-mode, so they run nightly rather
  than on every push, they need a p4est install, and the refinement is static.
  There is no gated dynamic-regrid result, and the default validation story is
  still the uniform FIELD path.
- **AMR-versus-uniform comparisons published before 2026-12-05 compared two
  different time steps.** `cfl_generic_system` (the forest path) and
  `cfl_system` (the structured path) carried different signal-speed estimates,
  so at the same configured CFL the forest run always took a smaller step —
  measured at 1.41x on the Shu vortex, reported at 2.3x on a strong-shock case.
  Both paths now evaluate one formula, `cfd_solver::inviscid_lambda`, and
  [`bench_cfl_consistency`](examples/bench_cfl_consistency/) gates them to
  round-off. Any AMR timing or agreement number quoted from before that date
  should be re-measured.
- The validated IBM drag story is two stationary analytic bodies at one steady
  Reynolds number each (2-D cylinder, 3-D sphere, both `Re = 20`), on
  converging-but-unconverged grids. `dkt_sedimentation` does move its bodies,
  but its gates are qualitative phase checks, not a quantitative FSI
  comparison — this is not a complete FSI solver.
- DEM-CFD and SPH-CFD seams live in dedicated `dev_couple_*` repositories.
- Most examples are written to expose the mechanism plainly. Expect to read and
  change Rust, not only edit input files.

## More Documentation

- [CONTRIBUTING.md](CONTRIBUTING.md) is the one page to read before adding a
  benchmark: what lives in your own directory, and why nothing else does.
- [docs/README.md](docs/README.md) indexes reference material.
- [docs/reference/conserved-variables.md](docs/reference/conserved-variables.md)
  explains the conserved state vector and how it moves through FIELD.
- [PLAN-dev_field_efvm.md](PLAN-dev_field_efvm.md) records the design plan and
  stack placement.
- [DISCLAIMER.md](DISCLAIMER.md) gives the broader ecosystem disclaimer.
