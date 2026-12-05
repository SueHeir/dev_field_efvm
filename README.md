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
| `cfd_solver` | flux assembly, CFL, RK integration, MUSCL, viscous terms, the opt-in per-step positivity tripwire, exact-time landing (`TimeTarget`), and the mesh-generic [`diagnostics`](crates/cfd_solver/src/diagnostics.rs) reductions (relative drift, conserved totals, the density non-vacuity probe) |
| `cfd_ibm` | ghost-cell immersed boundary and marker loads |
| `cfd_output` | CFD-specific VTK fields, the steady-state density-residual probe, requested-time snapshots, the long-run benchmark case recorder (`bench`), and the `.cfdmovie` snapshot recorder behind the [movie gallery](#movie-gallery) |
| `cfd_diag` | benchmark diagnostics: shock/contact/front locators with their measured sub-cell noise floor, and the convergence-ladder reduction (exact conservative restriction, L1/fractional error, fitted order, and the per-rung screen that tells round-off saturation from a real convergence stall) ([README](crates/cfd_diag/README.md)) |
| `cfd_steady` | steady-state acceleration: per-cell (local) CFL time stepping, a residual-history monitor, a steadiness stop criterion — all opt-in, all off by default |
| `cfd_verify` | the verification result sink: gated `check` rows, ungated `note` rows, non-vacuity `require` rows, and the `gate,case,metric,value,band,status` CSV ([README](crates/cfd_verify/README.md)) |
| `test_cfd` | top-level bundle and p4est-oriented tests |

## Validated Cases

These are the cases that currently deserve to be called validation, with their
limits attached. The declarative source of truth is **per bench**: each gate is
declared in ONE fragment owned by the directory it lives in —
`examples/<case>/bench.toml` for an example or benchmark,
`validation/rows/<id>.toml` for a gate that is a cargo test with no example
directory — carrying the reference, pass band, last measured value and known
weakness for that entry *and* the row it renders into the index.
[`validation/manifest.toml`](validation/manifest.toml) holds the rules (the
entry kinds, the `smoke`/`full` split, the membership boundary) and no entries;
an entry left there is fatal, not ignored.

Two readers, one declaration:
[`tools/registry.py`](tools/registry.py) generates
[`examples/VALIDATION.md`](examples/VALIDATION.md), reading every number a
`bench_*` row quotes out of that benchmark's own committed result file at
generate time rather than letting it be typed; and
[`validation/collect.py`](validation/collect.py) builds the plan that
[`validation/run.sh`](validation/run.sh) executes. CI asserts both: that the
committed index is what the fragments say, and that every fragment declares
what the harness needs.

Adding a benchmark therefore touches only `examples/bench_<name>/` — see
[CONTRIBUTING.md](CONTRIBUTING.md). Nothing is appended to a shared registry:
not the root `Cargo.toml` (`autoexamples = true` discovers
`examples/<dir>/main.rs` as the example target `<dir>`), not `run.sh` (it runs
the collected plan), not the index (it is generated), not `.gitignore` (the root
rules are generic; per-bench rules live in the bench's own file). That is a
throughput fix with a date on it: four approved benchmark PRs were thrown back
in ten minutes on 2026-12-05 because every bench appended to the same five
files.

Verification — of the discretisation and of the test machinery itself, rather
than of the physics — is indexed by
[`examples/VERIFICATION.md`](examples/VERIFICATION.md), which is **also
generated**. It is an index of long-form pages, and each page lives in the
directory that owns the evidence it is about: the libtest/MPI thread-safety
measurements in [`crates/cfd_test_harness/VERIFICATION.md`](crates/cfd_test_harness/VERIFICATION.md),
the exact-invariant and rank-invariance gates in
[`examples/bench_verification/VERIFICATION.md`](examples/bench_verification/VERIFICATION.md),
the AMR-seam order study in
[`examples/bench_amr_interface_order/VERIFICATION.md`](examples/bench_amr_interface_order/VERIFICATION.md),
the manufactured-solution cross-validation of the viscous operator in
[`examples/bench_mms_viscous_operator/VERIFICATION.md`](examples/bench_mms_viscous_operator/VERIFICATION.md),
the multi-rank viscous conservation study (a declared FAIL) in
[`examples/bench_viscous_periodic_shear/VERIFICATION.md`](examples/bench_viscous_periodic_shear/VERIFICATION.md),
and the behaviour-preservation proof of the result-sink harvest in
[`examples/bench_verification/VERIFICATION-harvest.md`](examples/bench_verification/VERIFICATION-harvest.md)
— two pages in one directory, which is allowed and is the point: two files do
not collide where two sections of one document do.
A benchmark that adds verification evidence writes its own page and declares it
with a `[[doc]]` block in its own `bench.toml`; it does not append to the index.
Prose cannot be derived from a result file, which is why this one is split by
owner rather than summarised from JSON the way `VALIDATION.md` is.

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
[`examples/bench_verification/VERIFICATION.md`](examples/bench_verification/VERIFICATION.md),
which [`examples/VERIFICATION.md`](examples/VERIFICATION.md) indexes. Its first
two gates are `smoke` and need neither MPI nor p4est.

**Demos — not validations.** [`sod_shock_tube`](examples/sod_shock_tube/) and
[`config_driven`](examples/config_driven/) run the end-to-end path and write
VTK, but compare against nothing and print no verdict.

Two caveats deserve spelling out. The vortex gates are smooth
manufactured-style Euler checks, not turbulence validation; the shock regime is
gated separately by `sod_exact_convergence`. The cylinder and sphere are single
steady, low-Re immersed-boundary drag points with a first-order
staircase/ghost-cell geometry error; they do not prove moving-body FSI, high-Re
shedding, wall modelling, or general industrial IBM accuracy.

## Movie Gallery

Every other figure in this repo is a static PNG, which is the wrong shape for a
*moving* shock. These are rendered from `.cfdmovie` snapshot streams written by
`cfd_output`'s `MovieWriterPlugin` during the benchmark runs themselves — the
same runs whose numbers the benches gate on, not re-runs made for the picture.

Each plate carries a **fixed** colour scale (taken once, over every frame), the
simulation time and step, and the host that did the arithmetic. GIFs are
embedded below; the MP4 beside each one keeps every frame at full resolution.

### Mach 20 cylinder bow shock — HLLC vs Rusanov, numerical schlieren

[![Mach 20 cylinder, numerical schlieren, HLLC vs Rusanov](examples/bench_carbuncle/movies/carbuncle_m20_schlieren_hllc_vs_rusanov.gif)](examples/bench_carbuncle/movies/carbuncle_m20_schlieren_hllc_vs_rusanov.mp4)

[MP4](examples/bench_carbuncle/movies/carbuncle_m20_schlieren_hllc_vs_rusanov.mp4)
· [pressure version](examples/bench_carbuncle/movies/carbuncle_m20_pressure_hllc_vs_rusanov.mp4)
([GIF](examples/bench_carbuncle/movies/carbuncle_m20_pressure_hllc_vs_rusanov.gif))
· bench [`bench_carbuncle`](examples/bench_carbuncle/)

`|∇ρ|` shaded the conventional way, so the shock is dark. Both panels are the
same case at the same step, 40 cells/D, SSP-RK3 at CFL 0.5, 12 000 steps. HLLC
(left) breaks the bow shock down into the kinked, forward-protruding nose that
gives this failure its name; Rusanov (right) holds a smooth, symmetric front
throughout. That is the benchmark's own verdict made visible — `bench_carbuncle`
records HLLC at M∞ = 20, 40 cells/D as **FAIL** (Kitamura grade 0, protrusion
P = 4.02 cells against a band of 1) and Rusanov as **PASS** (grade 2, P = 0.45
cells). The movie is not new evidence; it is the same run, watched.

### Woodward-Colella two interacting blast waves

[![Woodward-Colella blast waves, MUSCL vs first-order HLLC](examples/bench_blast_waves/movies/blast_waves_density.gif)](examples/bench_blast_waves/movies/blast_waves_density.mp4)

[MP4](examples/bench_blast_waves/movies/blast_waves_density.mp4)
· bench [`bench_blast_waves`](examples/bench_blast_waves/)

Density on the paper's domain to its reference time `t = 0.038`, N = 400,
reflecting walls. Left: MUSCL-minmod HLLC with SSP-RK3. Right: first-order
HLLC. The two blasts run inward, collide a little past mid-domain, and leave the
contact and shock structure of Woodward & Colella's Fig. 2; the first-order
panel smears the density peaks the limiter keeps. Frames are taken every
`2e-4` of **simulation** time rather than every N steps, because the CFL step
drops by more than an order of magnitude through the collision and a per-step
cadence would flash through exactly the part worth watching.

### Regenerating these

```bash
tools/make_movies.py --plan      # the case list and the exact remote script
tools/make_movies.py --run       # one mac-run job: build, run each case, gate
tools/make_movies.py --render    # local: .cfdmovie -> MP4 + GIF
```

`--run` needs a Mac (`~/projects/fleet/bin/mac-run`); `--render` needs only the
committed `.cfdmovie` streams, which `--run` leaves in the git-ignored
`examples/<bench>/out/movies/`. **ffmpeg is not installed anywhere in this
fleet** — the renderer re-execs itself under `uv run --with imageio-ffmpeg`,
whose wheel ships a static ffmpeg, and falls back to a Pillow-written GIF with a
printed warning if even that is unavailable. A missing MP4 never fails the
stage.

### The gate: recording does not change the run

A diagnostic that perturbs the run it measures is worse than none, so this is
gated twice. Both gates ran on 2026-12-05 on `Elizabeths-Mac-Mini` and again,
after the last source change, on `Elizabeths-Mac-Mini-2` (both
aarch64-apple-darwin); the transcript below is the second run:

* `cargo test -p cfd_output` — `recording_does_not_move_the_solution` steps the
  same app with and without the plugin and compares the final `CfdState` as raw
  **bit patterns**, then checks that the last recorded frame is exactly the
  `f32` image of that state. 14 tests, all passing.
* `tools/movie_gate.py` — runs a real bench case twice, recorded and not, and
  diffs every output file byte for byte. Measured:

  ```text
  [gate] ok    hllc1_N400.csv  identical, 24840 bytes
  [gate] ok    hllc1_N400.toml  differs only on allowlisted lines:
  [gate]        -wall_seconds = 0.126
  [gate]        +wall_seconds = 0.129
  [gate] ok    hllc1_N400_snapshots.csv  identical, 113892 bytes
  [gate] ok    last frame 'density' == float32(hllc1_N400.csv:rho) exactly, all 400 cells
  [gate] blast_hllc1_400: PASS
  [gate] ok    cyl.json  differs only on allowlisted lines:
  [gate]        -  "wall_seconds": 23.924,
  [gate]        +  "wall_seconds": 24.091,
  [gate] carbuncle_m20_n40_hllc: PASS
  ```

  Only wall-clock timings are allowed to differ, and every skipped line is
  printed rather than filtered away silently.

The stream format, its size argument, and what it cannot do (no AMR regrid, no
rank-count change mid-stream) are in
[docs/reference/movie-format.md](docs/reference/movie-format.md).

### Not in the gallery yet, and why

* **Double Mach reflection** — the obvious schlieren case, and the plugin is
  ready for it, but `examples/bench_double_mach_reflection/` is not on `main`;
  it is finished on the branch `auto/cfd-efvm-dmr-land-finished-branch`. Adding
  a `movies/` directory for a bench that does not exist here would be worse than
  waiting. Record it once that bench lands.
* **Underexpanded jet start-up** — no such bench exists in this repo on any
  branch yet.

## How To Run The Checks

From a fresh clone of this repo — FIELD and GRASS come from git, so no sibling
checkouts are needed (see "Pinning FIELD And GRASS" below):

```bash
source ~/projects/.build-env
validation/run.sh            # smoke: the fast gates, every push/PR
validation/run.sh full       # adds the heavy, MPI and p4est gates

python3 validation/collect.py plan full   # exactly what that will run, in order
python3 validation/collect.py check       # every fragment valid, parseable by python 3.9
python3 tools/registry.py check           # the committed index is what the fragments say
```

`run.sh` contains no list of gates: it executes the plan `collect.py` builds
from the per-bench fragments — and prints every gate deliberately left out of
the plan, by name, with the reason out of its own entry — so a new gate appears
in the set with no edit to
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

> **If you are here because `MeshScheduleSet: ScheduleSet` is "not satisfied",
> or because rustc says `expected trait grass_mpi::CommBackend, found trait
> CommBackend` — read this box and nothing else.**
>
> 1. It is **not** a FIELD or GRASS API break, and bumping either pin cannot fix
>    it. Your dependency graph contains **two** copies of GRASS.
> 2. Confirm it in one command, which answers in seconds and does not compile
>    anything:
>
>    ```bash
>    cargo metadata --format-version 1 | python3 -I ci/assert-single-copy.py "my graph"
>    ```
>
>    Exit 1 and `DUPLICATE grass_scheduler 2 copy/copies` with two sources named
>    confirms it. Exit 0 means look elsewhere — your graph is fine.
> 3. The cause is always the same: **one end of the FIELD↔this-repo pair reaches
>    GRASS by git URL and the other by a sibling path.** Usually that means you
>    are building a stale checkout of one of them, or you `[patch]`ed FIELD to a
>    path without patching GRASS too.
> 4. The fix: build from **fresh clones of `origin/main`** of this repo (no
>    siblings needed at all — cargo fetches FIELD and GRASS itself), or, if you
>    must work against a local checkout, use the `[patch]` recipe below and patch
>    **both** repos. Do not "fix" it by editing `[workspace.dependencies]`.
> 5. Do **not** try to match an error count against a previous report. The tally
>    for this fault is not reproducible even at fixed inputs (measured: 11 to 30,
>    see "What Was Measured"). Count the graph, not the errors.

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

The same break also shows up as the trait bound rather than the trait object,
depending on which crate rustc reaches first:

```text
error[E0277]: the trait bound `MeshScheduleSet: ScheduleSet` is not satisfied
  --> crates/cfd_boundary/src/lib.rs:219:53
   |   the trait `ScheduleSet` is not implemented for `MeshScheduleSet`
```

Both messages are the same fault: FIELD's `MeshScheduleSet` derives *one* copy's
`ScheduleSet`, and the `App` you hand it wants the *other* copy's. **It reads
like a FIELD API break and is not one** — no `MeshScheduleSet` variant and no
`add_update_system` signature changed.

There are two ways to cause it, and both have been seen on this box:

1. `[patch]` `field_*` to a sibling path checkout of FIELD whose *own* GRASS
   dependencies are path deps. FIELD then resolves GRASS through a path source
   while this workspace resolves it through the git source, and cargo keeps both.
2. Build a **stale checkout of this repo** (pre-`8abc3df`, i.e. before
   2026-07-12, when `[workspace.dependencies]` still said
   `grass_app = { path = "../grass/crates/grass_app" }`) next to a *current*
   FIELD. Then it is this workspace that resolves GRASS by path and FIELD that
   resolves it by git URL — the mirror image of case 1, with the same wall of
   errors. See "Do Not Trust The Shared In-Place Checkouts" below.

CI asserts the invariant directly, once per feature set ("Assert exactly one
GRASS and one FIELD (serial graph)" and "(mpi_backend graph)", driven by
`ci/assert-single-copy.py`), so a future reader does not have to re-diagnose it.
The guard reports the fault as two named sources rather than as a type error:

```text
  DUPLICATE grass_scheduler    2 copy/copies
              - 0.1.1 git+https://github.com/SueHeir/grass.git?branch=main#becbc61e...
              - 0.1.1 path+<...>/grass/crates/grass_scheduler/Cargo.toml
```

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
with the rest.)

Those nine lines are **verified at the current pin**, not just asserted: a fresh
clone of this branch with sibling clones of FIELD `2d9e56c8` and GRASS
`becbc61e`, that exact `.cargo/config.toml`, and `ci/assert-single-copy.py` on
both feature sets gives `ASSERT_PATCHED_RC=0` (9 crates, serial) and
`ASSERT_PATCHED_MPI_RC=0` (10 crates, `mpi_backend`), with all ten `grass_*` /
`field_*` packages reporting a local path source and none a git one. The escape
hatch works; it is simply not the thing this repo commits, for the reasons
tabulated below.

### The Two Sibling Layouts

The trap in that recipe is that `../field` and `../grass` mean *whatever those
checkouts happen to contain*, and both FIELD and this repo have had **two
different layouts** for their GRASS dependency. Both switched from path deps to
the git URL on **2026-07-12** — FIELD in `68fa455`, this workspace in `8abc3df`,
the same day. On or after that commit a checkout takes GRASS by git URL and
patching `field_*` to it keeps the graph single-copy. *Before* it, a checkout
resolves GRASS through its own sibling directory instead — which is the
duplicate-GRASS graph and the error wall above.

So the layout question is not "is this checkout recent?" but "is it on or after
2026-07-12?", and the one-line answer is the manifest itself:

```bash
grep -E '^grass_app' ../field/Cargo.toml          # git = ... → fine; path = ... → duplicate
git -C ../field rev-parse --short HEAD
```

### Do Not Trust The Shared In-Place Checkouts

This is not hypothetical, and it is not only FIELD. Measured on elizabeth-hpc,
2026-12-05:

| checkout | HEAD | commit date | GRASS layout |
|---|---|---|---|
| `~/projects/field` | `0d20256` (branch `main`) | 2026-07-06 | **path dep** |
| `~/projects/dev_field_efvm` | `da60f9e` (branch `main`) | 2026-07-06 | **path dep** |
| `~/projects/grass` | `a92f4f3` (branch `docs/readme-coupling-model`) | 2026-07-12 | n/a, not on `main` |
| `origin/main` of FIELD | `2d9e56c` | 2026-12-05 | git URL |
| `origin/main` of this repo | `6c11274` | 2026-12-05 | git URL |

Both shared working copies are frozen **six days before** the migration — they
are the last pre-switch vintage of each repo — and `~/projects/grass` is not even
on `main`. Anyone who "checks the cross-repo build" out of those directories is
measuring July, and anyone who mixes *one* stale directory with a *fresh* clone
of the other gets the duplicate-GRASS graph and reads it as a FIELD API break.
That is exactly how `field-dev-field-efvm-grass-source-mismatch` came to be
reported against a manifest that had already been correct for five months.

**Work from fresh clones of `origin/main`, and name the revisions you measured.**
This section's own evidence was produced that way; see "What Was Measured" below.

### Checking a graph yourself

You can run CI's single-copy assertion locally against your own (possibly
patched) graph, which is the point of checking `cargo metadata` instead of the
committed lock:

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

Nightly drift reporting is not the same as *having built against* FIELD `main`.
On 2026-12-05 the committed lock still pinned FIELD at `8732e02`, about a hundred
commits behind `origin/main`, which is why a downstream check against FIELD
`main` was not covered by anything in this repo. The pin is now `2d9e56c8`.

It took **three** bumps on the same day to get there, and that is the normal
state of affairs rather than an accident. FIELD `origin/main` went
`8732e027` → `f2d1f575` → `5c1dc207` → `2d9e56c8` on 2026-12-05 while this one
branch was being verified: eleven commits in the first interval and seven in the
second, so a pin that was `origin/main` at breakfast was eighteen commits behind
by the evening. Each bump invalidated the *verification*, never the *fix* — the
manifest did not change across any of them, only the lock.
**"Builds against FIELD `main`" is a claim with a timestamp on it**, which is why
every table below names the revision it measured instead of saying "`main`", and
why the thing this repo actually gates is the single-copy *invariant*
(`ci/assert-single-copy.py`, every push) rather than a revision.

Because of that bump, documents elsewhere in this repo that say "the pinned FIELD
commit `8732e027`" — `examples/VERIFICATION.md`,
`examples/bench_amr_interface_order/README.md`, `validation/manifest.toml` — are
naming the **previous** pin. They are left as written on purpose: each records
what its author measured, at the commit they measured it at, and rewriting the
revision would invent provenance they do not have. The structural claim all three
rest on was re-checked against the new pin and still holds: `ForestMesh` still
implements `field_core::CartesianMesh` at `2d9e56c8`
(`crates/field_p4est/src/mesh.rs:414`; it was line 408 at `8732e027`, and 414 at
`5c1dc207` too). No gate depending on it is invalidated by the bumps.

The last seven commits, `5c1dc207..2d9e56c8`, are **not** a behaviour change for
anything here: their only `src/` diff is `crates/field_core/src/hierarchy.rs`
+108 lines, every one of them inside `mod tests` (a closed-form multilinear
restriction check on a four-level stretched ladder), and the rest is a new
`examples/bench_hierarchy_restrict/`, `examples/VERIFICATION.md` and
`examples/INDEX.md`. Nothing in `field_core`, `field_amr` or `field_p4est` that
this workspace calls moved, so that bump needed re-running, not re-deriving.

One of the eleven FIELD commits in `f2d1f575..5c1dc207` is a **behaviour** fix,
not a docs change: `cbac0a1` ("a face centroid is the face centre, and each face
is emitted once") changes `field_amr` face geometry. The gates in this repo that
read forest face geometry are the five `test_cfd` p4est targets
(`p4est_cutcell`, `p4est_euler`, `p4est_isentropic_vortex_order`, `p4est_muscl`,
`p4est_regrid`), and they are green on the new pin — see "What Was Measured".
What is *not* covered is `examples/bench_amr_interface_order`, an on-demand
benchmark whose committed JSON was produced at `8732e027`; nothing in this change
re-ran it, and its numbers should be treated as measured at the old pin until it
is.

### Why The Git Source, Not A Committed `[patch]`

Two fixes were available for the cross-repo breakage. This repo takes the first
and keeps the second only as a local-development escape hatch, deliberately
uncommitted:

| | **git source, both ends** (chosen) | **committed `.cargo/config.toml` `[patch]`** (rejected) |
|---|---|---|
| fresh clone | `git clone && cargo build` works with no siblings | needs two sibling checkouts that the manifest cannot verify exist |
| reproducibility | `Cargo.lock` pins exact FIELD and GRASS commits; CI and a developer build the same bytes | the graph depends on whatever `../grass` is checked out at, so two developers can get different physics from the same commit |
| the invariant | holds by construction — both ends name one URL | holds only if the patch covers **both** repos; patching FIELD alone *is* the bug |
| cost of a local GRASS edit | edit `../grass`, add the `[patch]` above (git-ignored), `cargo build` — and GRASS rebuilds from source each time the patch is added or removed, because the patched and unpatched graphs have different fingerprints | the same edit, with no `[patch]` step — cheaper by one file |
| cost of *not* editing GRASS (the common case) | nothing | you still pay the sibling-checkout requirement, forever, for a workflow most work never uses |
| failure mode when wrong | CI's single-copy assertion goes red with the two named sources | silently builds the wrong GRASS, or a duplicate graph, for anyone whose siblings differ |

The deciding argument is the fourth and fifth rows together: a committed `[patch]`
makes the *rare* case (editing GRASS locally) one file cheaper and the *common*
case (building this repo at all) permanently more fragile, and it moves the
single-copy invariant from "true by construction" to "true if every developer's
`../field` and `../grass` happen to agree" — which the table in "Do Not Trust The
Shared In-Place Checkouts" shows they do not. A committed `[patch]` would have
pointed at `~/projects/grass`, which has been on a feature branch, not `main`.

So: the `[patch]` recipe is **documented and git-ignored**, not committed. A
local GRASS edit costs you writing those nine lines once into
`.cargo/config.toml`, plus one from-scratch GRASS rebuild when you add or remove
them; and the assertion command under "Checking a graph yourself" above tells you
immediately whether your patched graph is still single-copy.

### What Was Measured

All of this was produced from **fresh clones of `origin/main`**, never from the
shared in-place checkouts, for the reason in "Do Not Trust The Shared In-Place
Checkouts" above. Revisions:

| repo | revision | note |
|---|---|---|
| `dev_field_efvm` | `40dea6ab` | this branch's tip, merged onto `origin/main` `6c11274`, 2026-12-05; `ce54a79a` is the commit inside it that moves the pin, and `da60f9e` (2026-07-06) is what the stale-checkout reproduction used |
| `field` | `2d9e56c8` | `origin/main`, 2026-12-05 — **now the pinned revision**; was `5c1dc207`, before that `f2d1f575`, and `8732e027` before that, all on the same day |
| `grass` | `becbc61e` | `origin/main`, 2026-07-21 — already the pinned revision, unchanged |

**The break, reproduced twice.** Both configurations give a duplicate GRASS
(`grass_app`, `grass_derive`, `grass_mpi`, `grass_scheduler` each at 2 copies,
one `git+...#becbc61e` and one `path+.../grass/crates/...`), and
`ci/assert-single-copy.py` exits 1 on both:

| configuration | errors | breakdown |
|---|---|---|
| **A** — `dev_field_efvm` `da60f9e` (path-dep vintage) with fresh `../field` `2d9e56c8` and `../grass` `becbc61e` as siblings. This is the reporter's setup. | **26** (25 `E0277`, 1 `E0308`) | 15 `cfd_solver/src/lib.rs`, 7 `cfd_ibm/src/lib.rs`, 3 `cfd_ibm/src/sphere.rs`, 1 `cfd_boundary/src/lib.rs` |
| **B** — today's tree (`ce54a79a`, the pin-bump commit) with the four `grass_*` workspace deps rewritten to `../grass/crates/*` and `field_*` left on the git URL, `../grass` `becbc61e`. | **30** (29 `E0277`, 1 `E0308`) | 15 `cfd_solver/src/lib.rs` + 1 `time_target.rs` + 1 `positivity.rs`, 7 `cfd_ibm/src/lib.rs`, 3 `cfd_ibm/src/sphere.rs`, 3 `cfd_boundary/src/lib.rs` |

Both rows were re-measured on 2026-12-05 against FIELD `2d9e56c8`, each in its
own empty `CARGO_TARGET_DIR`; `ASSERT_A_RC=1`, `CHECK_A_RC=101`,
`ASSERT_B_RC=1`, `CHECK_B_RC=101`. Both counts came out identical to the ones
measured against FIELD `5c1dc207` earlier the same day, per-file breakdown
included — which is the expected result, since the fault is in the dependency
graph and not in any FIELD API.

Configuration A reproduces the reported counts exactly — "15 errors in
`cfd_solver` and 1 in `cfd_boundary`" — and adds the 10 in `cfd_ibm` the report
did not mention. Verbatim, `cargo check --workspace --keep-going
--message-format short`:

```text
crates/cfd_solver/src/lib.rs:79:55: error[E0308]: mismatched types: expected trait `grass_mpi::CommBackend`, found trait `CommBackend`
crates/cfd_solver/src/lib.rs:762:49: error[E0277]: the trait bound `MeshScheduleSet: ScheduleSet` is not satisfied: the trait `ScheduleSet` is not implemented for `MeshScheduleSet`
crates/cfd_boundary/src/lib.rs:219:53: error[E0277]: the trait bound `MeshScheduleSet: ScheduleSet` is not satisfied: the trait `ScheduleSet` is not implemented for `MeshScheduleSet`
error: could not compile `cfd_boundary` (lib) due to 1 previous error
error: could not compile `cfd_ibm` (lib) due to 10 previous errors
error: could not compile `cfd_solver` (lib) due to 15 previous errors
```

And in full format, which is the part that makes the diagnosis rather than the
tally — rustc names **both** copies, one in the cargo git checkout and one in the
sibling directory, for the same trait at the same line of the same file:

```text
error[E0308]: mismatched types
   --> crates/cfd_solver/src/lib.rs:79:55
    |
 79 |     halo_exchange_forward_all(mesh.halo_plan(), &reg, &*comm.0);
    |     -------------------------                         ^^^^^^^^ expected trait `grass_mpi::CommBackend`, found trait `CommBackend`
    |
note: there are multiple different versions of crate `grass_mpi` in the dependency graph
   --> /home/suehr/.cargo/git/checkouts/grass-d67cddf09f9fdbca/becbc61/crates/grass_mpi/src/lib.rs:176:1
    |
176 | pub trait CommBackend: Send + Sync + 'static {
    | ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ this is the expected trait
    |
   ::: <...>/configA/grass/crates/grass_mpi/src/lib.rs:176:1
    |
176 | pub trait CommBackend: Send + Sync + 'static {
    | -------------------------------------------- this is the found trait
```

```text
error[E0277]: the trait bound `MeshScheduleSet: ScheduleSet` is not satisfied
    --> crates/cfd_boundary/src/lib.rs:219:53
     |
 219 |         app.add_update_system(boundary_system::<M>, field_core::MeshScheduleSet::Boundary);
     |                                                     ^^^^ the trait `ScheduleSet` is not implemented for `MeshScheduleSet`
     |
note: there are multiple different versions of crate `grass_scheduler` in the dependency graph
    --> <...>/configA/grass/crates/grass_scheduler/src/param/mod.rs:1186:1
     |
1186 | pub trait ScheduleSet: Copy + Clone + std::fmt::Debug + 'static {
     | ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ this is the expected trait
     |
    ::: /home/suehr/.cargo/git/checkouts/grass-d67cddf09f9fdbca/becbc61/crates/grass_scheduler/src/param/mod.rs:1186:1
```

Both notes point at `becbc61` on *both* sides. **The two GRASS copies are the
same source revision**; they differ only in how cargo reached them. That is the
single clearest proof that this is not a FIELD or GRASS API break and that no
amount of bumping either pin can fix it — only making the two ends name one
source can.

This README previously recorded **28** for a configuration reached the other way
(`[patch]`ing `field_*` to a path-dep-vintage FIELD), with the same per-file
distribution as B except for the two non-`lib.rs` `cfd_solver` errors. That
number is not re-measured here and is superseded by A and B, which name their
configuration and their three revisions.

**The tally for this fault is not reproducible even at fixed inputs, and that is
why error counts for it do not agree between reports.** `cfd_solver` depends on
`cfd_boundary` (`crates/cfd_solver/Cargo.toml:23`), so under a plain
`cargo check --workspace` (no `--keep-going`) cargo *may* abandon `cfd_solver`
once `cfd_boundary` fails — but whether it does is a **race** with how far
`cfd_solver`'s own rustc has already got, not a property of the flag. Measured
directly: **four** independent fresh trees of configuration A, each cloned from
the same `da60f9e`, each with its own empty `CARGO_TARGET_DIR`, each run plain:

| run | `$?` | errors | files |
|---|---|---|---|
| 1 | 101 | **26** | `cfd_boundary` 1, `cfd_solver` 15, `cfd_ibm` 10 |
| 2 | 101 | **26** | `cfd_boundary` 1, `cfd_solver` 15, `cfd_ibm` 10 |
| 3 | 101 | **26** | `cfd_boundary` 1, `cfd_solver` 15, `cfd_ibm` 10 |
| 4 | 101 | **11** | `cfd_boundary` 1, `cfd_ibm` 10, **no `cfd_solver` line at all** |

Three of four printed the full 26 without being asked to keep going; one printed
11. An earlier revision of this section recorded that 11 as *the* plain-check
answer and explained the 26 by target-directory state. That explanation is
**withdrawn**: these four runs differ in nothing but scheduling, and they
straddle both numbers. With `--keep-going` the count was 26 every time it was
measured (A), which is the only reason this document quotes 26 for A at all.

So: **count the *graph*, not the errors.** `ci/assert-single-copy.py` gives one
answer — `DUPLICATE grass_scheduler 2 copy/copies`, with both sources named —
regardless of build order, flags, parallelism or target-directory state, which
is why it and not an error tally is what CI gates.

**The fix, verified from a clean clone pair.** `git clone` of this repo into an
otherwise empty directory, with `cargo` fetching FIELD `2d9e56c8` and GRASS
`becbc61e` from their git sources itself — no sibling directories anywhere, no
`[patch]` — then the single-copy assertion, a release build of the whole
workspace with all targets, and the whole test suite. Every exit code below was
read from `$?` directly, never through a pipe:

| | mini-1 (`aarch64-apple-darwin`, cargo 1.100.1) | elizabeth-hpc (`x86_64` Linux, cargo 1.96.1) |
|---|---|---|
| clone | `CLONE_RC=0` | `CLONE_RC=0` |
| no siblings, no `.cargo/config.toml` | `ls` of the clone's parent shows `repo` only; `ls .cargo` → *No such file or directory* | same |
| single-copy, serial graph | `ASSERT_RC=0` (9 crates) | `ASSERT_RC=0` (9 crates) |
| `cargo build --release --workspace --all-targets --locked` | `BUILD_RC=0` (78 units compiled) | `BUILD_RC=0` (78 units compiled) |
| `cargo test --release --workspace --locked` | `TEST_RC=0` — 55 binaries, **215 passed, 0 failed** | `TEST_RC=0` — 55 binaries, **215 passed, 0 failed** |
| single-copy, `mpi_backend` graph | `ASSERT_MPI_RC=0` (10 crates) | n/a |
| build + test with `dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | `BUILD_MPI_RC=0` (14 further units), `TEST_MPI_RC=0` — 64 binaries, **222 passed, 0 failed** | **not run**: elizabeth-hpc has no p4est, so `field_p4est`'s build script cannot run there |
| the five p4est test targets named explicitly (`p4est_cutcell`, `p4est_euler`, `p4est_isentropic_vortex_order`, `p4est_muscl`, `p4est_regrid`) | `TEST_P4EST_RC=0` — 5 binaries, **7 passed, 0 failed** | n/a |

Both hosts cloned `40dea6ab`, pushed to GitHub and fetched back by branch name —
not a working copy, and not the bare pin-bump commit. Only this README changes
after it. The clone is the whole proof: cargo had to resolve FIELD and GRASS from
their git sources with nothing on disk to help it. The run was repeated at this tip
(rather than only at `ce54a79a`, the commit that moves the pin) because merging
`origin/main` in between brought two example `main.rs` files with it, which
changes the build and test surface; it also raises the passed counts from 210
to 215 serial and 217 to 222 under `mpi_backend`, all from benchmark work that
landed on `main` while this branch was being verified. The `mpi_backend` arm used mini-1's `P4EST_PREFIX=~/compute/opt/p4est`
(p4est 2.8.7, installed on both minis 2026-12-04); that arm is **Mac-only** here,
which is also why the serial arm is the one with two hosts. The lock's git
sources, read out of the fresh clone rather than asserted:

```text
source = "git+https://github.com/SueHeir/field.git?branch=main#2d9e56c8c289c57c16c79c54e365357b0de64ff8"
source = "git+https://github.com/SueHeir/grass.git?branch=main#becbc61ec714c1923986815d22b2779a46a9507f"
```

Test counts from a Mac and from Linux agree exactly — same 55 binaries, same 215
passed — so nothing here is sensitive to the last bits of floating point; the
64-vs-55 binary count is the nine p4est/MPI test targets the feature set adds,
not a difference between hosts. The whole mini-1 leg took 76 s of wall clock
(`mac-run exit=0 host=mini-1 wall=76s`); that is **not** a from-scratch compile
time. The clone got its own empty `target/` (403 MB when done, 78 units
compiled), but `RUSTC_WRAPPER=sccache` with the mini's shared cache served most
of the codegen. Speed here is evidence about the cache, not about the build.

One honest wrinkle in that leg: the first attempt at the last row exited **101**
with zero tests run, because `-p test_cfd` was passed `dev_field_efvm`'s
`mpi_backend` feature, which cargo rejects when the root package is not selected
— and the failure was invisible to a `grep '^error'` because cargo's output was
colour-escaped. Re-run as `-p test_cfd --features test_cfd/mpi_backend
--color never` it is the `TEST_P4EST_RC=0` above. The five targets were in any
case already covered green by the `TEST_MPI_RC=0` workspace run on the row above;
the named-target row exists only to prove the feature wiring reaches them.

**One thing the invariant does *not* require: that the two repos pin the same
GRASS revision.** FIELD's own `Cargo.lock` pins GRASS `b804e720` (2026-07-12);
this repo's pins `becbc61e` (2026-07-21, grass `origin/main`), eight commits
later. That is not a second copy and not a defect: a dependency's lockfile is
never consulted, so when this workspace is the root there is exactly one GRASS
in the graph and this repo's lock chooses it — which is what the assertions above
measure. Matching the two revisions would mean pinning GRASS *backwards* off
`origin/main` to satisfy a lockfile cargo does not read. **Source identity is the
invariant; revision agreement is not.**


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
- [docs/reference/movie-format.md](docs/reference/movie-format.md) specifies the
  `.cfdmovie` snapshot stream and the gate that keeps recording inert.
- [PLAN-dev_field_efvm.md](PLAN-dev_field_efvm.md) records the design plan and
  stack placement.
- [DISCLAIMER.md](DISCLAIMER.md) gives the broader ecosystem disclaimer.
