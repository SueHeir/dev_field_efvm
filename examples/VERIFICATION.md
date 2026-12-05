# dev_field_efvm Verification Gates

Following DIRT's split (`~/projects/dirt/examples/VERIFICATION.md`): a
**validation** compares against something this repo did not produce; a
**verification** is a real gate — it exits non-zero when a number leaves its
band — but it compares the code to **itself**. A verification is therefore
evidence that the implementation is self-consistent, parallel-safe and
convergent, and is **not** evidence that the physics is right.

The physical-fidelity index is [`VALIDATION.md`](VALIDATION.md); the declarative
source of truth for references and bands is
[`validation/manifest.toml`](../validation/manifest.toml), and this table lists
every `[[verification]]` entry in it.

| gate | what it pins | mode | result |
|---|---|---|---|
| [bench_vortex_order](bench_vortex_order/README.md) gate 1 — observed order of accuracy | the formal spatial order of each flux × reconstruction combination, in L1 and L2 of **density and entropy**, on a 5-level ladder 32²…512² after one domain crossing of the Yee1999 isentropic vortex | full (both Macs) | **FAIL recorded, by design** — see [`VALIDATION.md`](VALIDATION.md) for the full row; MUSCL+MC+HLLC PASS on all four metrics (1.956/2.000/2.078/2.146), MUSCL+MC+Rusanov FAIL on L1(rho) at 1.667, both first-order rows FAIL all four |
| [bench_vortex_order](bench_vortex_order/README.md) gate 2 — long-time dissipation | how much of a vortex the solver still carries after 50 domain crossings: peak-vorticity decay, peak-density-deficit decay and entropy production per crossing, at 64²/128²/256², with the CFL held fixed across resolutions | full (both Macs) | **PASS for MUSCL, FAIL for the first-order contrast, 256² partial.** MUSCL+MC+HLLC at 128² keeps **78.2% of peak vorticity and 72.6% of core depth after 50 crossings** (64²: 22.0% / 22.2%), and its decay rate falls 6.17× from 64² to 128² (band ≥ 2.5). First-order HLLC keeps 1.0% / 4.7% and its rate ratio is **0.976 — FAIL**, i.e. not converging at all. Entropy production positive and falling with refinement everywhere; no run went non-physical. 256² **WITHHELD past 7 of 50 crossings** (wall-clock cap); over those 7 the vortex is undamaged (99.97% core depth) and λ_deficit falls 13.2× from 128² |
| [bench_vortex_order](bench_vortex_order/README.md) gate 3 — MPI rank-count invariance | whether the same 128² problem gives the same L1 density error on 1, 2, 4 and 8 ranks, and whether the agreement is bitwise or only to a reduction-order tolerance | full, needs MPI | **Mixed, by design** — first-order HLLC **PASS**: max relative deviation 5.115e-15 across np = 1/2/4/8 (band 1e-12), and **not bitwise** (the four IEEE-754 patterns differ in the last 2–3 mantissa bits; the global L1 is a sum of per-rank partial sums and FP addition is not associative). MUSCL+MC **FAIL**: 8.454e-5 / 4.108e-4 / 5.292e-4 / 6.185e-4, i.e. 7.3× the serial error at 8 ranks, because `cfd_solver` drops to first order on every partition seam |
| `cfl_consistency_dt_agreement` ([bench_cfl_consistency](bench_cfl_consistency/README.md)) | that the structured and forest CFL paths compute the same timestep | full, needs MPI + p4est | PASS — worst relative difference 2.264e-16 (band 1e-13) |
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |

## Why gates 1–3 are split between the two indexes

`bench_vortex_order` gate 1 is listed in **both** files on purpose, and the
distinction is not cosmetic:

- **Gate 1 is a validation.** The isentropic vortex is a closed-form solution of
  the 2-D compressible Euler equations published by someone else (Yee, Sandham &
  Djomehri 1999, with every constant taken from NASA/CR-208350 §3.1), and the
  expected orders — 1 for piecewise-constant Godunov, 2 for MUSCL — are
  properties of the *schemes*, not of this code. It appears in
  [`VALIDATION.md`](VALIDATION.md).
- **Gates 2 and 3 are verifications.** Yee et al. stop at `t = 100`, 10 crossings
  of this box, so the 50-crossing dissipation numbers have no external reference
  and are gated on self-consistency under refinement. Rank-count invariance
  compares the code to itself by construction. Neither belongs in
  `VALIDATION.md`.

## What these gates do not cover

Read the per-benchmark weakness sections, not this list. The headline limits of
the vortex gates: smooth periodic flow activates **no limiter and no shock
path**, so they are complementary to — and must be read alongside —
[`bench_blast_waves`](bench_blast_waves/README.md) and
[`bench_carbuncle`](bench_carbuncle/README.md), where the flux that is most
accurate here is the one that fails. The long-time gate holds the CFL fixed
across resolutions so that numerical dissipation is not confounded with
time-integration error; the price is that the two cannot be *separated* by that
sweep. Uniform Cartesian mesh only, 2-D, inviscid.
