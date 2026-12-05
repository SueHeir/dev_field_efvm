# `bench_axisymmetric` — the axisymmetric (r–z) formulation

Almost every plume–surface-interaction and atmospheric-entry benchmark in the
literature is axisymmetric: the Crist (1966) and Addy (1981) Mach-disk
correlations, the Lamont & Hunt (1980) and Rodrigues et al. (2024) impinging
jets, Billig spheres, the Mach-8 double cone, Fire II, arc-jet hemispheres.
Before this directory, `dev_field_efvm` could only run them as 3-D quarter
domains, which costs roughly the transverse cell count more than an r–z run of
the same resolution — so the fine grids the correlations need were out of reach.

The formulation lives in `crates/cfd_axisym`, as plugins. **No FIELD change was
needed**: the whole cylindrical metric is expressible from outside the substrate
as a wrapper type that implements `FvMesh + StructuredMesh + CartesianMesh` by
delegating topology to `UniformMesh` and re-measuring volumes and face areas.

| piece | crate / module | tier |
|---|---|---|
| cylindrical cell volumes, face areas, physical face normals | `cfd_axisym::mesh` | mesh metric (generic; see *Promotion* below) |
| hoop-pressure source `+p/r` on the radial momentum | `cfd_axisym::source` | CFD physics |
| axis boundary condition at `r = 0` | `cfd_axisym::axis_bc` | CFD physics |
| slip wall with a non-grid-aligned normal | `cfd_axisym::axis_bc` | CFD physics |
| face-area-based axisymmetric CFL | `cfd_axisym::source` | CFD physics |
| rotated-frame Riemann flux wrapper | `cfd_axisym::rotated` | CFD numerics |

## Why the metrics are exact, and why that matters

`r` is a linear function of position, so the integral of `r` over a
straight-sided cell or face is its **centroid** value times the measure:

```
V = π (r_hi² − r_lo²) Δz = 2π · r_centroid · ΔA          (exact, not midpoint)
A = 2π · r_face-centroid · L_face                        (exact, any orientation)
```

Pair that with a `p/r_c` source and the discrete source becomes `2π p ΔA`,
**independent of `r_c`** — which is exactly what the discrete face sum leaves
over for a uniform pressure field, *including* on the cell that touches the
axis, where the inner face area is identically zero. The two cancel in exact
arithmetic, cell by cell. That is why gate 1 below is a round-off gate rather
than an `O(Δr²)` tolerance gate, and it is the single thing axisymmetric solvers
most often get wrong.

## Gate 1 — free-stream and quiescent preservation, including the axis row

`bench_axisym_freestream`. Evidence tier: **verification** (an exact property of
the equations; no external reference).

Sixteen combinations: two states (supersonic free stream along the axis;
quiescent gas) × two schemes (HLLC 1st order; MUSCL-HLLC with the
monotonized-central limiter, which reconstructs *through* the axis ghost and so
also exercises the axis BC) × two grids (plain r–z, and the sheared cone grid at
`20°`, whose face normals are not grid axes) × two resolutions
(`32×24`, `64×48`).

**Pass band, fixed before running.** `E = max over owned cells and over the five
conserved components of |U(t_N) − U(0)| / S`, with `S` the component's own scale
(`ρ`; `ρ·max(|u_z|, a)` per momentum component; `ρe`). After `N = 200` SSP-RK3
steps at CFL 0.5: **PASS if `E ≤ 1e-12` and `E_axis ≤ 1e-12`**, on *both*
resolutions. A non-finite or non-positive state anywhere is an automatic FAIL.

Running both resolutions is what makes the gate meaningful: round-off is
grid-insensitive, whereas a mis-quadratured hoop term leaves a residual scaling
like `p·Δr/r` that *grows* as the axis row is refined.

**A normalisation that was changed, recorded rather than hidden.** The first
version normalised momentum by `ρ·(1 m/s)`. For the free-stream case that is the
same thing (`|u_z| = 900 m/s > a`), but for a gas at rest it is not a relative
error at all — the only momentum scale in a still gas is the acoustic one,
`ρa ≈ 343 kg/(m²s)`. Under the wrong floor the two quiescent sheared cases read
`1.8e-12` and `1.3e-12` and would have been recorded FAIL. The floor is now
`ρ·max(|u_z|, a)`, and the raw absolute drift `D_abs` is printed in every row so
a reviewer can apply either normalisation without re-running anything.

**Honest weakness.** This gate says a uniform state is preserved exactly. It
says nothing about whether the hoop term has the right *magnitude* — the
cancellation would also be near-exact for a source `λp/r` with `λ` merely close
to 1. Gate 2 is what pins the coefficient.

**Result (2026-12-05, elizabeth-hpc, x86_64-linux, release): PASS, all 16
cases.** Worst relative drift `E = 2.74e-14` (quiescent, MUSCL-HLLC, sheared,
32×24) against the `1e-12` band; worst axis-row value `E_axis = 2.36e-14`; the
free-stream cases sit at `1.4e-16`–`8.8e-15`. `E` does **not** grow from 32×24 to
64×48, which is the signature of round-off rather than of an `O(Δr)` source
error. Full table in `out/freestream.log` / `out/freestream.json`.

## Gate 2 — Taylor–Maccoll cone

`bench_axisym_cone`. Evidence tier: **validation**, against the Taylor–Maccoll
ODE integrated independently of the solver in `taylor_maccoll.rs`.

Reference: G. I. Taylor and J. W. Maccoll, *The Air Pressure on a Cone Moving at
High Speeds*, Proc. Roy. Soc. London A **139**(838):278–311 (1933),
`doi:10.1098/rspa.1933.0017`. Procedure (shock-angle iteration, isentropic
surface-pressure recovery) per J. D. Anderson, *Modern Compressible Flow*, 3rd
ed., §10.4; oblique-shock relations §4.3–4.4.

Why a cone is the right gate here: at the same half-angle and Mach number a cone
has a weaker shock and a lower surface pressure than a 2-D wedge, and the whole
difference is the `cot θ` term of the Taylor–Maccoll equation — whose
finite-volume image is precisely the cylindrical face area plus the `p/r` source.
`--no-hoop` runs the same grid and scheme with the source switched off, as a
control.

**The reference is checked before it is used** (`--self-check`, logged to
`out/tm_self_check.log`): RK4 step-size convergence to `1e-7` relative in both
`β` and `p_w/p₁`; the `θ_c → 0` Mach-angle limit; and the cone-below-wedge
inequality at all nine `(M, θ_c)` pairs. The last of these is the check that
would catch a sign error in the `cot θ` term. At `M = 2, θ_c = 30°` the *wedge*
shock detaches while the cone shock does not, which is the relieving effect
stated as plainly as it can be.

**Why the cone is a body-fitted wall and not an immersed boundary.** A Cartesian
r–z grid can align with the axis or with the cone surface, not both. Staircasing
the cone into a ghost-cell IBM would cap the observed order at ~1 no matter how
good the r–z operator is, and the r–z operator is what is under test. So the grid
is sheared (`shear = tan θ_c`): the logical line `y = 0` *is* the cone surface,
the wall is a slip wall with an oriented normal, and the axis is simply outside
the fluid domain — which, for a cone, it genuinely is. Gate 1 exercises the axis
row; gate 2 exercises the non-grid-aligned face normals.

**Set-up.** `γ = 1.4`, inviscid, apex at the origin, `z ∈ [0, 1]`. The outer
boundary is the ray `r = H + z tan θ_c` with `H = 1.5 · (tan β_ref − tan θ_c)`,
which places the *entire* outer boundary upstream of the shock, so it is a clean
free-stream supersonic inflow with no shock crossing it. Free stream
non-dimensionalised to `a∞ = 1`. MUSCL-HLLC with the monotonized-central
limiter. Marched 6 free-stream flow-throughs of the domain length, CFL 0.4.

**Measurements**, in the self-similar band `z/L ∈ [0.5, 0.9]`:

* **Surface pressure at matched `θ`.** The first interior row sits a half-cell
  off the wall, where the exact pressure is *not* the wall value (conical flow
  has a radial pressure gradient), so each cell is compared against the ODE at
  its own polar angle: `E_p = mean(p_num/p_exact(θ_cell) − 1)`. The wall value
  `p_exact(θ_c)` is reported as well, but the gate is on the matched-`θ` ratio,
  which carries no half-cell offset bias.
* **Shock angle.** For each axial column, the radial density profile goes through
  `cfd_diag::detect_features` — the repo's shared sub-cell locator, so this
  benchmark does not invent its own detection rule. The outermost feature is the
  shock at radius `r_s`; `β_i = atan(r_s/z_i)`; the reported `β` is the mean over
  columns and the column-to-column spread is reported as its uncertainty.
* **Field error and observed order.** `L1 = mean|p_num − p_exact(θ)|/p∞` over
  band cells with `θ_c ≤ θ ≤ β`, and `L1_smooth`, the same with cells within 3
  cell-widths of the captured shock excluded.

**Pass band, fixed before running**, at the finest grid of each `(M, θ_c)`:

| id | quantity | band |
|---|---|---|
| P1 | surface pressure at matched `θ`, `|E_p|` | `≤ 0.02` (2 %) |
| P2 | shock angle, `|β_num − β_ref|` | `≤ 0.5°` |
| P3 | observed order on `L1_smooth` | reported; weakly gated `≥ 0.8` |

`P3` is deliberately weak. A shock-capturing scheme on a grid the shock is not
aligned with converges at first order in the shock's own neighbourhood, and that
error pollutes the smooth region downstream of it; demanding 2 would be demanding
something the method does not claim. A run stopped by the wall-clock cap is never
a PASS — it reports `stop_reason = wall_clock` and is WITHHELD.

**Result: PARTIAL — 4 of the 18 ladder cases were run.** Both Mac minis were at
their job-slot limit with other fleet work (`mac-run` reported *all slots busy*
on both hosts) and the local build queue was saturated with worker jobs, so the
ladder was run directly and only four cases finished inside the time budget
(the M = 4 and M = 8 cases take 3–4 minutes each at `nr = 40`; `cone_m4_t30_n40`
ran 4855 steps in 197 s on a box also running ten other worker jobs).
What ran, at `nr = 40` with MUSCL-HLLC/MC:

| M | `θ_c` | `E_p` | `β_num` | `β_ref` | `Δβ` | `L1_smooth` | verdict |
|---|---|---|---|---|---|---|---|
| 2 | 10° | −0.01387 | 30.3956° | 31.2061° | **−0.8105°** | 1.502e-3 | **FAIL** (P2) |
| 2 | 20° | −0.01337 | 37.7015° | 37.7959° | −0.0945° | 1.242e-2 | PASS |
| 2 | 30° | −0.01080 | 48.0682° | 48.0791° | −0.0109° | 2.193e-2 | PASS |
| 4 | 30° | −0.00726 | 36.9535° | 36.9373° | +0.0162° | 2.243e-1 | PASS |

The reference self-check PASSed for all nine `(M, θ_c)` pairs
(`out/tm_self_check.log`).

Reading this honestly: the surface pressure is within 1.4 % everywhere it was
measured — comfortably inside the 2 % band and, notably, biased *low* in all
three cases, which is the direction a captured shock's smearing would push it.
The shock angle is excellent at 20° and 30° (0.09° and 0.01°) and fails at 10°
by 0.81°. That failure is where it would be expected: at `M = 2, θ_c = 10°` the
density jump across the shock is the weakest in the matrix (`p₂/p₁ = 1.29`), the
column-to-column spread of the located shock is `0.22°` — three times any other
case's — and this is the coarsest grid in the ladder. It is reported as a FAIL
rather than explained away; whether it is a resolution effect is exactly what the
`nr = 80` and `nr = 160` rungs would settle, and those were not run.

**The remaining 14 cases (all of `M = 4` and `M = 8`, and the whole `nr = 80`
rung) are WITHHELD — not run, not estimated.** No observed order (`P3`) is
reported, because an order needs at least two rungs of the ladder and only one
was completed. A follow-up goal carries the rest.

**Honest weaknesses.**

* No completed grid ladder, so no observed order — see above.
* The sheared grid is uniform in `(x, y)`, so cells near the apex are the same
  size as cells at the outflow while the flow structure there is `L/z` times
  finer. The apex is a genuine singularity of conical flow and is never resolved;
  that is why every measurement is restricted to `z/L ∈ [0.5, 0.9]`.
* Inviscid. A real cone's boundary layer raises the surface pressure slightly
  through displacement. The comparison is with the inviscid ODE, so it is
  self-consistent, but it is not a comparison with experiment.
* The reference is an ODE this repository integrates, checked against its own
  analytic limits and against the wedge inequality — **not** against Sims,
  *Tables for Supersonic Flow around Right Circular Cones at Zero Angle of
  Attack*, NASA SP-3004 (1964), which is not in the local literature drop. A
  cross-check against those tables is the obvious strengthening and is recorded
  as a follow-up.
* Serial only (see `cfd_axisym::mesh` on scope). The r–z cost is the point, so
  this has not been the binding constraint.

## Gate 3 — under-expanded jet Mach-disk standoff, r–z vs 3-D quarter domain

**WITHHELD.** Not run. The r–z and 3-D-quarter-domain cross-check of Mach-disk
standoff at a shared pressure ratio and resolution was scoped for this directory
and is not here: it needs a *position-dependent* inflow patch (a nozzle exit
occupying part of one boundary), which `cfd_boundary::BoundaryCondition` cannot
express — its contract is `ghost(interior, side, eos)`, with no face position —
so it needs either a new positional-BC seam or an example-local `Boundary`-phase
system. That is a a design decision about a shared trait, not something to decide
under a time cap, and the 3-D half of the comparison is the expensive half.
Recorded as a follow-up goal rather than rushed. Nothing in this directory claims
or implies that cross-check has been made.

## Reproducing

```sh
cargo build --release --bin bench_axisym_freestream --bin bench_axisym_cone
python3 examples/bench_axisymmetric/sweep.py            # runs everything, writes plots/
```

`sweep.py` regenerates `out/*.json`, `out/*.log` and the committed plots, and
prints the PASS/FAIL table. Individual cases:

```sh
./target/release/bench_axisym_freestream
./target/release/bench_axisym_cone --self-check
./target/release/bench_axisym_cone --mach 4 --theta-deg 20 --nr 80 \
    --flux muscl_hllc --json out/cone_m4_t20_n80.json
./target/release/bench_axisym_cone --mach 4 --theta-deg 20 --nr 80 --no-hoop   # control
```

`examples/bench_axisymmetric/run_cases.sh <jobs> <mach:theta:nr> ...` runs a
subset in parallel on one host; the ladder is embarrassingly parallel across
cases.

## Promotion

`cfd_axisym::mesh::AxisymmetricMesh`'s cylindrical volumes and face areas are
generic mesh metrics, not CFD. Under the FIELD rule ("useful for me, and useful
for someone else") they belong in `field_core`: a conduction / material-response
tier solving `ρc ∂T/∂t = (1/r)∂(r k ∂T/∂r)/∂r + ∂(k ∂T/∂z)/∂z` on a heat-shield
cross-section needs the identical `2π r̄` volumes and areas, and so would an
axisymmetric FEM tier — that is the named second consumer. They are implemented
here instead because it turned out **no FIELD change was needed at all**, and a
benchmark PR that also moves a cross-repo pinned dependency is two changes rather
than one. The move is a follow-up.
