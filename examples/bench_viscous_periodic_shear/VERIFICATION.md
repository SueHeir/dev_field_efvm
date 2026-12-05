<!-- This page is one of the per-directory verification write-ups indexed by
     examples/VERIFICATION.md. It was SPLIT OUT of that file (where it was
     hand-appended on 2026-12-05) by the per-bench-registries restructure, so
     that two benchmarks adding verification evidence at once touch two
     different files instead of colliding on one. The text is unchanged apart
     from relative links, which are one directory deeper now, and this comment.
     Declared by the `[[doc]]` block in this directory's bench.toml. -->

## Viscous conservation on a triply periodic decaying shear layer (1/2/4/8 ranks)

**Benchmark:** [`bench_viscous_periodic_shear`](./) ·
**Evidence tier: exact-invariant** · **Result: FAIL** (15 of 108 gated checks;
all 15 are the energy row, plus one band-derivation FAIL of this benchmark's own)
· **Hosts:** both Mac minis via `mac-run`, `aarch64-apple-darwin`, host recorded
in every JSON · **Date:** 2026-12-05

### What it gates

A cube with **no boundary at all** — triply periodic, built on FIELD's new
`HaloPeriodicity` rank-wrap halo — carrying a sinusoidal shear layer plus two
cross modes on a uniform drift, with `μ = 0.75 Pa·s` (`Re ≈ 56`), HLLC, SSP-RK3
and a fixed `dt`. In such a domain total mass, **all three** momentum components
and total energy are exact invariants of the discrete system. Run at 1, 2, 4 and
8 MPI ranks on two mesh levels (`32³`/400 steps and `64³`/800 steps — the same
physical time), gating per-rank-count drift, rank-count invariance of the totals,
four non-vacuity floors, an independent numpy recomputation of the initial
totals, a leaky-boundary negative control and an **inviscid control**.

Why it had to exist: `bench_verification`'s conservation gate and every walled
viscous box give the energy row a free pass (an adiabatic wall has zero mass and
heat flux by construction, so total energy comes out invariant whether or not the
viscous energy flux `Σ_i τ_{i,d} ū_i − q_d` telescopes) and make momentum
un-gateable (a wall exerts a real impulse). Only a boundary-free box makes all
five rows live at once.

### Pass bands — derived, declared before the first run, not moved

With `ε = 2.22e-16`, headroom `10`, `N_c = n³` cells and `N_f = 3n³` faces (on a
triply periodic mesh every face is interior), `N_sub = 3·steps`:

```text
  band_drift(n, steps)        = 10 ε ( sqrt(N_sub N_f) + sqrt(N_c) )
  band_rank_initial(n)        = 10 ε · 2 sqrt(N_c)
  band_rank_final(n, steps)   = 2 band_drift + band_rank_initial
```

= `2.452e-11` at `32³`/400 and `9.760e-11` at `64³`/800. The same closed form is
written in `main.rs` and in `sweep.py`, and `sweep.py` asserts the two agree to
`1e-15` before gating. The Rust binary writes raw numbers and the bands and **no
verdict**; every PASS/FAIL is computed in `sweep.py`.

### Result

**Mass and all three momenta PASS at every rank count on both levels**, at
`3.4e-14` to `2.5e-12`. **Energy FAILs at every rank count on both levels:**

| level | 1 rank | 2 ranks | 4 ranks | 8 ranks | band |
|---|---|---|---|---|---|
| `32³`, 400 steps | 7.91e-08 | 1.05e-07 | 1.10e-07 | 1.20e-07 | 2.452e-11 |
| `64³`, 800 steps | 3.43e-08 | 4.54e-08 | 4.80e-08 | 5.21e-08 | 9.760e-11 |

Worst case 4900× over the band. It is **already 3200× over on one rank** — the
rank count only adds more of the same kind of face — and it **halves when `h`
halves** at fixed physical time, which is a discretisation signature, not a
round-off one.

Controls, all PASS: the `validate_periodic_mesh` truth table (6/6); the initial
totals against an independent numpy recomputation (worst row 7.5e-13 vs
2.27e-12); the leaky-boundary negative control (worst row 3.76e-4, **1.5e7×** the
band, so the gate has teeth); the four non-vacuity floors (KE drops 10–11 %,
tangential derivatives still at 93–94 % of their analytic initial value, `ρ > 0`,
round-off floor nine orders below the energy converted); and — load-bearing —
the **inviscid control**: the identical box, IC, halo, reduction and step count
with `SolverConfig::viscous = false` lands its energy row at `2.74e-14` (`32³`)
and `8.42e-14` (`64³`), six orders *inside* the band the viscous run misses.

### The defect, and a minimal reproducer

`assemble_viscous` builds both faces of every cell from the canonical
`(low, high)` pair, so an interior face is bit-identical from both of its owners
and telescopes exactly. A **seam** face is evaluated twice — as
`(last interior, high ghost)` and as `(low ghost, first interior)` — and a ghost
has `has_grad == false`, so `viscous_face_flux` takes its `(true,false)` branch
on one copy and its `(false,true)` branch on the other, pulling the tangential
gradient from the *last* interior cell in one and the *first* in the other.
Those cells are `(n−1)h` apart, so the two fluxes assigned to one physical face
differ at `O(h)`.

`--mode seam` measures that with no time integration in the measurement
(`n = 16³`, mini-1): the seam-face viscous energy flux differs between its two
copies by up to **11.7 %** (`3.49e2 W/m²` on z), with `|Δτ|` up to `10.2 Pa`.

Momentum survives because the only tangential entries reaching
`stress[i] = μ(g[i][n] + g[n][i])` are `∂u_n/∂x_j`, whose seam mismatch sums to
zero over the seam plane by periodicity in `x_j`. The energy flux is
`Σ_i τ_{i,n} ū_i`, a product of the mismatched stress with the local velocity,
which does not. Hence exactly one of the five rows fails — the one no walled box
could have tested.

Reproducer (serial, no MPI launcher, seconds):

```bash
cargo build --release -p dev_field_efvm \
    --bin bench_viscous_periodic_shear --features mpi_uniform
./target/release/bench_viscous_periodic_shear --mode seam  --n 16 --steps 160
./target/release/bench_viscous_periodic_shear --mode shear --n 16 --steps 160
./target/release/bench_viscous_periodic_shear --mode shear --n 16 --steps 160 --inviscid
```

`8.87e-08` on the energy row with the viscous term on, `1.08e-14` with it off,
band `5.53e-12`.

**This corrects a recorded claim.** `assemble_viscous`'s rustdoc and the followup
`cfd-efvm-viscous-tangential-halo` both describe the one-sided tangential
gradient, and both say *"the normal derivative, the conduction term and the
conservation property are unaffected"*. The conservation property **is**
affected, on the energy row, at `O(h)`, on one rank, at any seam. The fix is the
same (a halo-exchanged cell-gradient field, or a 26-neighbour halo in FIELD) but
it is a conservation defect, not a parallel-reproducibility nicety.

### The second FAIL is this benchmark's own band

`G3 initial_mass` at `64³`, 1 vs 2 ranks: `3.223e-12` against `2.274e-12`.
`band_rank_initial`'s `sqrt(N_c)` is a random-walk model, right for the
mixed-sign momentum and energy rows (which land at `3e-14`–`5e-13`) and **wrong**
for the mass row, which is `N_c` copies of exactly `ρ₀h³` so every rounding
biases the same way. The correct deterministic bound is `2(N_c−1)ε = 1.164e-10`
(Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002,
Thm 4.1), and the measurement is 36× inside it. `sweep.py` prints that bound as
a diagnostic beside the gate. The band is **not** moved; the FAIL stands and
`cfd-efvm-periodic-shear-mass-band-rederive` is proposed to re-derive it.

### The `cfd_boundary` predicate this needed

`cfd_boundary::validate_periodic_mesh` previously refused *any* decomposed
periodic mesh (`any_periodic && !halo_plan().is_serial()`), which pinned every
periodic benchmark in the repo to one rank — including the periodic momentum arm
of the conservation gate above. It is now per axis and reads against FIELD's
`HaloPeriodicity` contract: a periodic axis is accepted on any rank count if the
halo plan wraps it, accepted on an undecomposed mesh if it does not, and refused
otherwise with the axis named. `periodic_wrap_system` now skips any axis the plan
wraps — mandatory, since the `Halo` phase runs first and under a rank split those
ghosts hold a *different rank's* data than the rank-local opposite slab. Six unit
tests in `crates/cfd_boundary/src/lib.rs` plus `--mode predicate` cover the truth
table. Nothing else in `cfd_boundary` changed.

The FIELD pin moves `8732e027 → 2d9e56c8` for `HaloPeriodicity`; the bump and the
predicate change were verified together on `mini-1` —
`cargo build --release --workspace` clean, `cargo test --release --workspace`
**215 passed / 0 failed across 56 test binaries**.

**This supersedes the "serial-*only* by construction" weakness recorded under
"Discrete conservation in a closed box" above**, and the matching sentence in
[`bench_verification/README.md`](../bench_verification/README.md): FIELD now has the
rank-wrap exchange and the predicate no longer refuses a decomposed periodic
mesh. Those two texts are owned elsewhere and are not edited here.

### Where this is weak

Nine weaknesses in
[the benchmark README §6](README.md#6-weaknesses--where-this-test-is-weak).
The load-bearing one, stated before any number was measured: **a periodic box is
the easiest conservation test there is.** Every face is interior, every flux is
scattered twice from the same data, and the telescoping identity is close to
arithmetically forced. A PASS here would say only that the viscous flux is a
difference of face fluxes and that the periodic halo feeds both sides of a face
the same data. It says **nothing about a wall** — not `NoSlipWall`'s momentum
reflection, not the adiabatic energy condition, not the shear stress a wall
reports. Also: `μ` is 4×10⁴ times air's; conserved is not accurate; one mesh
family, face-only halo, no AMR, no graded mesh; the `O(h)` scaling is two points;
and rank-invariance of a *total* is implied by conservation and is therefore not
independent evidence that the solver is rank-invariant (it is not — see the
defect above).
