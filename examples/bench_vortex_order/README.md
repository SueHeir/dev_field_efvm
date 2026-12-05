# Isentropic Vortex: Order of Accuracy, Long-Time Dissipation, Rank Invariance

**Status:** VALIDATION (gate 1) + VERIFICATION (gates 2, 3) — **FAIL recorded, by design**
**Evidence tier:** analytical, exact solution of the 2-D compressible Euler equations
**Primary reference:** Yee, H. C.; Sandham, N. D.; Djomehri, M. J., *Low Dissipative
High Order Shock-Capturing Methods Using Characteristic-Based Filters*,
**NASA/CR-208350** = RIACS Technical Report 98.11 (May 1998); published as
*J. Comput. Phys.* **150**(1):199–238 (1999), [doi:10.1006/jcph.1998.6177](https://doi.org/10.1006/jcph.1998.6177).
§3.1 "Isentropic Vortex Evolution", eqs. (3.1)–(3.6). Fleet lead row: `benchmarks.csv` **V05**.

![gate 1: convergence](plots/order_convergence.png)
![gate 2: long-time dissipation](plots/longtime_dissipation.png)
![gate 3: rank invariance](plots/rank_invariance.png)

`examples/isentropic_vortex` already advected this vortex. It ran **one** scheme
(HLLC, 1st order), four grids, and one tenth of a domain crossing, and reported
one number: the L1 density error. That is enough to catch a miswired flux and
nothing else. This benchmark turns the same exact solution into the repo's
formal smooth-flow evidence: five grids, four gated flux/reconstruction
combinations plus one diagnostic, **two** norms of **two** fields, 50 domain
crossings, and four MPI rank counts.

---

## 1. The problem, and where every constant comes from

Yee et al. superimpose an **isentropic** (δS = 0) perturbation on a uniform free
stream with ρ∞ = p∞ = T∞ = 1 and γ = 1.4 (their eqs. 3.1–3.2):

```
(δu, δv) = (β / 2π) · exp((1 − r²)/2) · (−ŷ,  x̂)
      δT = −(γ − 1) β² / (8 γ π²) · exp(1 − r²)
```

with `(x̂, ŷ) = (x − x_v0, y − y_v0)` and `r² = x̂² + ŷ²`. Because entropy is
uniform the rest of the state follows exactly (their 3.3–3.6):

```
T = 1 + δT        ρ = T^(1/(γ−1))        p = ρ^γ
u = u∞ + δu       v = v∞ + δv
```

In an inviscid periodic box this is an exact solution that simply translates at
`(u∞, v∞)` without changing shape, so the discretization error is known
pointwise at every instant.

| parameter | value used here | where in Yee1999 |
|---|---|---|
| vortex strength β | **5** | "Density contours of the initial vortex with strength β = 5" (Fig. 3.1); §3.1 states β is the vortex strength in eqs. (3.1)–(3.2) |
| core radius `r_c` | **1** (unit length) | eqs. (3.1)–(3.2) use **unmodified** `r`; there is no `r/r_c` scaling, so the core radius is the problem's unit length |
| free stream | ρ∞ = p∞ = T∞ = **1** | §3.1: "p∞, ρ∞ … are chosen to be … = 1"; "T∞ = 1.0" |
| γ | **1.4** | §3.1: "γ = 1.4" |
| mean flow (u∞, v∞) | **(1, 0)** | §3.1: "case 1 is a stationary (steady) vortex with (u∞, v∞) = (0,0), and case 2 is a horizontally convecting vortex with (u∞, v∞) = (1, 0)". This benchmark is **case 2** |
| free-stream Mach | **0.845154** | *derived*: `c∞ = √(γ p∞/ρ∞) = √1.4`, so `M∞ = u∞/c∞ = 1/√1.4`. Yee et al. do not print a Mach number for this case |
| periodic box | **10 × 10**: `0 ≤ x ≤ 10`, `−5 ≤ y ≤ 5` | §3.1.3 "Boundary Effects" runs "the same test case … on the same smaller computational domain of 0 < x < 10 and −5 < y < 5 … the grid is now 81 × 81", i.e. Δx = Δy = 0.125. Figs. 3.6–3.8 label it "the small computational box (81 × 81)" |
| vortex centre | **(5, 0)** = box centre | §3.1.1 puts the stationary vortex at `(x − x_v0, y − y_v0) = (25, 0)` in the 0–50 box and §3.1.2 the convecting one at `(5, 0)`; in the 10 × 10 box the centre is `(5, 0)` either way |
| boundaries | **periodic in x and y** | §3.1: periodic BCs are used in both directions for the two vortex cases; non-periodic BCs with the stable treatments of Gustafsson & Olsson (1995) are named as future work |

**Three deliberate deviations from Yee1999, stated rather than hidden.**

1. *Yee et al. ran a long box, not a periodic square, for the convecting case.*
   Their §3.1.2 uses `0 ≤ x ≤ 110` at 881 × 81 so the vortex never reaches a
   boundary in `t = 100`. We use their §3.1.3 square box closed periodically,
   because a periodic square is what makes "one domain crossing" and "50 domain
   crossings" well defined and what lets the same grid be refined 32² → 512².
2. *Resolution.* Yee et al. fix Δ = 0.125 (an 81² grid on this box). The ladder
   here spans Δ = 0.3125 (32²) to Δ = 0.01953 (512²); 81² sits between the 64²
   and 128² rungs.
3. *Time.* Yee et al.'s longest vortex run is `t = 100`, which is 10 crossings
   of this box. Gate 2 runs **50** crossings (`t = 500`), five times further.
   Gate 2 is therefore gated on self-consistency under refinement, **not**
   against a published number; it is a verification, not a validation.

### The exact solution on a periodic box has an error floor

A single translated Gaussian vortex is not *exactly* a solution of the periodic
problem: the periodic images overlap. The reference state is evaluated at the
nearest image (minimum-image displacement), leaving the next-nearest images as a
floor. At `r = L/2 = 5`, `exp(1 − r²) = exp(−24) ≈ 3.8e−11`, so the density
floor is ≈ **1e−11** — four orders of magnitude below the finest-grid error the
ladder reaches, and so not a factor in any of the three verdicts.

### Why entropy is the second gated field

For this vortex `S ≡ 1` everywhere and for all time, so the exact
`s = ln(p/ρ^γ)` is **identically zero**. The norm of the computed `s` *is* an
error norm, with no reference solution to evaluate and no dependence on where
the vortex happens to be. It is also the field a dissipative scheme corrupts
first, which is exactly the quantity a plume or wake calculation cares about.

---

## 2. What is run

| gate | configuration | parallelism |
|---|---|---|
| **1 — order** | ladder 32², 64², 128², 256², 512²; one domain crossing (`t = 10`); L1 and L2 of (ρ − ρ_exact) and of s; combinations {1st-order, MUSCL+monotonized-central} × {HLLC, Rusanov}, plus MUSCL+minmod with HLLC as a diagnostic; SSP-RK3; CFL 0.4 at **every** level | serial, periodic |
| **2 — long-time** | 50 domain crossings (`t = 500`) at 64², 128², 256²; peak \|ω\|, peak density deficit `1 − min ρ`, and `⟨ρ s⟩` sampled at every crossing; MUSCL+MC+HLLC, with 1st-order HLLC as the dissipation contrast; **CFL 0.4 held fixed across resolutions** | serial, periodic |
| **3 — ranks** | 128², 200 fixed SSP-RK3 steps, CFL 0.4, np = 1, 2, 4, 8; global L1 density error compared across rank counts, both as a relative deviation and bitwise | `mpirun`, **transmissive** sides |

Gate 3 cannot be periodic. FIELD has ordinary adjacent-rank halo links and **no
periodic rank-wrap exchange**; `cfd_boundary::validate_periodic_mesh` refuses a
decomposed periodic mesh rather than silently evolving a different problem. Gate
3 therefore uses zero-gradient sides and a step count short enough that the
vortex stays ≳ 4 core radii from every boundary, where the exterior state is the
mean flow to ~1e−7.

Gate 3 compares a **fixed step count**, not a fixed end time, so every rank
count performs exactly the same arithmetic on the same states and any difference
is a decomposition artefact and nothing else. (dt itself is identical: it comes
from a global `all_reduce_min_f64`, and min is exact and order-independent.)

---

## 3. Pass bands (declared before the sweep ran)

Every band below was committed in `config.toml` in
`bench_vortex_order: pre-register the three bands, with the Yee1999 constants`,
**before** any result existed. Nothing here was widened afterwards.

**Gate 1.**
- 1st-order (piecewise-constant Godunov) fitted order ∈ **[0.80, 1.25]**, for
  each of L1(ρ), L2(ρ), L1(s), L2(s).
- MUSCL + monotonized-central fitted order ∈ **[1.70, 2.25]**, same four metrics.
- Error must decrease monotonically with refinement.
- RMS residual of the least-squares `ln err` vs `ln N` fit ≤ **0.15** (natural-log
  units). This is the band that decides whether a fitted order *means* anything:
  a large residual says the ladder is not in the asymptotic range, so the slope
  is a chord across two regimes rather than an order.
- MUSCL + **minmod** is recorded as a **diagnostic, not a gate**: `cfd_solver`
  documents that minmod zeros the slope at every smooth extremum and therefore
  lands near 1.6 on this problem by construction. Gating it at 2 would be
  gating a band nobody derived.

**Gate 2.** No literature magnitude exists for 50 crossings, so the band is
structural, and chosen so it cannot be satisfied by a scheme that merely fails
quietly:
- entropy production `⟨ρs⟩(t) − ⟨ρs⟩(0)` ≥ 0 at every resolution (the discrete
  second law; a negative value would be a bug, not dissipation);
- positivity held for all 50 crossings (ρ > 0, p > 0, finite ω);
- the per-crossing decay rate `λ_ω = −ln(peak|ω|(n)/peak|ω|(0))/n` must fall by a
  factor ≥ **2.5** per mesh doubling. A formally 2nd-order scheme would give 4;
  2.5 leaves room for the limiter and for the decay being finite-amplitude rather
  than asymptotic.

**Gate 3.** Max relative deviation of the global L1 density error between any two
rank counts ≤ **1e−12**, and the report must state plainly whether the agreement
is bitwise or only to a reduction-order tolerance.

---

## 4. Results

<!-- RESULTS -->

---

## 5. Where this is weak

These are the reasons not to over-read the numbers above.

1. **Smooth periodic flow exercises no limiter and no shock path.** The whole
   point of this case is that it is smooth, which means the TVD limiter never
   activates on a genuine discontinuity, the HLLC middle wave never has to
   resolve a strong contact, and positivity is never stressed. Nothing here
   gates the shock path. For that, see
   [`bench_blast_waves`](../bench_blast_waves/README.md) (Woodward & Colella
   interacting blast waves), [`bench_carbuncle`](../bench_carbuncle/README.md)
   (Quirk odd–even decoupling and the cylinder carbuncle — where HLLC **fails**),
   and `cargo test -p cfd_solver --test sod_exact_convergence`. The two sets are
   complementary and must both be read: the flux that wins here (HLLC, lowest
   error on smooth flow) is the one that carbuncles there.
2. **The long-time run conflates numerical dissipation with time-integration
   error unless the CFL is held fixed, so it is held fixed.** CFL = 0.4 at every
   resolution means `dt ∝ h`, so SSP-RK3's `O(dt³)` error and the spatial
   `O(h^p)` error refine together and the measured decay is a property of the
   *scheme*, not of an independently chosen timestep. The price is that the two
   error sources cannot be separated by this sweep: a run holding `dt` fixed
   while refining `h` would be needed to attribute the residual, and it is not
   run here. This is stated as a limit, not resolved.
3. **Gate 2 has no independent reference.** Yee et al. stop at 10 crossings of
   this box. The 50-crossing numbers are self-consistency only.
4. **Gate 3 is not periodic and therefore not the same problem as gates 1–2.**
   It uses transmissive sides because FIELD cannot rank-wrap a periodic halo.
   The rank-invariance statement is about the solver's decomposition, not about
   the periodic problem.
5. **Gate 3's MUSCL failure is a property of the scheme, not of MPI.**
   `cfd_solver::muscl_flux_system` reconstructs a face's far side only when
   `is_local_cell(other)`, and `compute_slopes_system` zeroes the slopes of every
   non-local cell, so every face on a rank-partition seam drops to first order.
   That is a documented accuracy caveat in `cfd_solver`; this gate measures its
   size. It is not fixed here.
6. **`mpirun`'s exit status is not usable as the gate-3 pass signal.** At every
   rank count, including np = 1, OpenMPI 5.0.11's `prterun` reports "exited
   without calling finalize" and returns nonzero even when every rank succeeded;
   `grass_mpi::finalize_mpi()` resets its lifecycle statics but MPI is evidently
   not finalized before the process exits. `sweep.py --verdict` therefore decides
   gate 3 from the CSVs. A fix belongs in `grass_mpi`, which this track may not
   edit, so it is reported as a follow-up.
7. **One mesh topology, no AMR, 2-D, inviscid.** Uniform Cartesian only. The
   p4est forest path has its own order test
   (`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`); this benchmark
   does not cover refinement seams, cut cells, or viscous walls.
8. **Results are aarch64/macOS.** Every number was produced on the Mac minis
   (`aarch64-apple-darwin`, Apple M6); the host of each run is recorded in
   `out/log/`. Floating-point results can differ in the last bits from
   x86_64/Linux, which is well inside every band here except gate 3's bitwise
   question — and gate 3's answer there is "not bitwise" on one platform, so it
   is not bitwise, full stop.

---

## 6. Run it

```bash
# plan only, no compute
examples/bench_vortex_order/sweep.py --plan

# one release build per Mac, then the whole matrix concurrently on both
examples/bench_vortex_order/sweep.py --build
examples/bench_vortex_order/sweep.py --run

# apply the pre-stated bands, then regenerate the committed plots
examples/bench_vortex_order/sweep.py --verdict
examples/bench_vortex_order/sweep.py --plot
```

A single case, by hand:

```bash
cargo build --release --bin bench_vortex_order --features mpi_uniform
./target/release/bench_vortex_order order    examples/bench_vortex_order/config.toml --combo muscl-mc-hllc
./target/release/bench_vortex_order longtime examples/bench_vortex_order/config.toml --case muscl-mc-hllc@256 --max-secs 3000
mpirun -np 4 ./target/release/bench_vortex_order ranks examples/bench_vortex_order/config.toml
```

`mpi_uniform` is a lighter feature than `mpi_backend`: the latter also pulls
`field_p4est`, which needs a p4est install and so cannot build on the Macs,
whereas gate 3 only needs `field_core`'s Cartesian rank decomposition.

Membership, references and bands for the whole set are declared in
[`validation/manifest.toml`](../../validation/manifest.toml);
[`examples/VALIDATION.md`](../VALIDATION.md) and
[`examples/VERIFICATION.md`](../VERIFICATION.md) are the indexes.
