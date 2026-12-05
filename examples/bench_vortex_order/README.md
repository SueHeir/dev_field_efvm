# Isentropic Vortex: Order of Accuracy, Long-Time Dissipation, Rank Invariance

**Status:** VALIDATION (gate 1) + VERIFICATION (gates 2, 3) — **FAIL recorded, by design**
**Evidence tier:** analytical, exact solution of the 2-D compressible Euler equations
**Primary reference:** Yee, H. C.; Sandham, N. D.; Djomehri, M. J., *Low Dissipative
High Order Shock-Capturing Methods Using Characteristic-Based Filters*,
**NASA/CR-208350** = RIACS Technical Report 98.11 (May 1998); published as
*J. Comput. Phys.* **150**(1):199–238 (1999), [doi:10.1006/jcph.1998.6177](https://doi.org/10.1006/jcph.1998.6177).
§3.1 "Isentropic Vortex Evolution", eqs. (3.1)–(3.7).

**Fleet lead row:** `benchmarks.csv` **V05** — *"Isentropic vortex convergence |
2-D Euler smooth | Observed order of accuracy (target ~2) | Standard isentropic
vortex, periodic | Yee1999 | exact solution | T0 | Also run across p4est AMR
levels and MPI partitions"*. Of that row's two extensions, the **MPI-partition**
half is gate 3 here; the **p4est AMR** half is deliberately *not* — it is
[`bench_amr_interface_order`](../bench_amr_interface_order/README.md) and
`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`, which already own it,
and which this benchmark must not duplicate. The row is a lead only: every
constant below comes from the primary source, and §1 says which sentence of it.

![gate 1: convergence](plots/order_convergence.png)
![gate 2: long-time dissipation](plots/longtime_dissipation.png)
![gate 3: rank invariance](plots/rank_invariance.png)

`examples/isentropic_vortex` already advected this vortex. It ran **one** scheme
(HLLC, 1st order), four grids, and `t = 1` — which on its own set-up (mean flow
(0.5, 0.5), so |u| = 0.707) is about **one fourteenth** of a domain crossing —
and reported one number: the L1 density error. That is enough to catch a miswired flux and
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
uniform the rest of the state follows exactly (their 3.3–3.7):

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
| periodic box | **10 × 10**: `0 ≤ x ≤ 10`, `−5 ≤ y ≤ 5` | §3.1, verbatim: *"Figure 3.1 shows the initial vortex covering a domain of 0 < x < 10 and −5 < y ≤ 5."* The grid on that box is 81 × 81 (a figure caption reads *"for the small computational box using a 81 x 81 grid"*), i.e. Δx = Δy = 0.125, which §3.1.2 confirms is the spacing used throughout |
| vortex centre | **(5, 0)** = box centre | §3.1.1 puts the stationary vortex at `(x − x_v0, y − y_v0) = (25, 0)` in the 0–50 box and §3.1.2 the convecting one at `(5, 0)`; in the 10 × 10 box the centre is `(5, 0)` either way |
| boundaries | **periodic in x and y** | §3.1, now quoted verbatim: *"Periodic boundary conditions (BCs) in both directions are traditionally used for these test cases. Since the code reduces to lower-order central base schemes near the boundary points, and nonreflecting BCs are not used, non-periodic BCs simulations would provide the opportunity to examine the effect of the sizes of computational boxes on preserving the vortex core during time evolution."* Re-extracted 2026-12-05 — see the provenance note below |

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
4. *Time step.* Yee et al. fix the **time step**, not the CFL: §3.1.2, verbatim,
   *"The time step, Δt = 0.04, is fixed for all runs, as is the vortex strength,
   β = 5."* This benchmark fixes the **CFL** instead (0.4 at every level, so
   `dt ∝ h`), and that is deliberate: a fixed Δt across a 32² → 512² ladder
   would hold the time-integration error constant while the spatial error fell,
   so the measured order would be the *time* order at the fine end and the
   *space* order at the coarse end, and a long-time dissipation rate measured
   that way would be a property of Δt rather than of the mesh. Gate 2's whole
   weakness argument depends on this choice; see §5.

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

### Provenance note: the primary source was re-read for this branch

Every row of the table above was checked on 2026-12-05 against the full text of
the primary source, not against `benchmarks.csv` and not against another
benchmark's write-up. The fleet's collected copy
(`complete/papers/scihub_10.1006_jcph.1998.6177.pdf`) lives on a NAS share that
was not mounted on this host, so the **NTRS copy of the same report** was used:

```
NASA/CR-1998-208350 = RIACS Technical Report 98.11
https://ntrs.nasa.gov/api/citations/19980201047/downloads/19980201047.pdf
sha256 3309ed1a9d09239c6dff1c0f43014bc1d9fe36ad9ddeab4600f8eb26dd4e970d
61 pages; text extracted with pypdf
```

That re-read **resolved** the one provenance weakness this README had carried:
the periodic-boundary sentence had been reconstructed from a column-scrambled
OCR and was flagged as such. In the NTRS copy it extracts cleanly, in one piece,
and says what the reconstruction said it said — so the boundaries row above is
now a verbatim quotation and the weakness is retired rather than merely
re-asserted. It also corrected two small citation details (the conservative-state
equations run to (3.7), not (3.6); the 10 × 10 box is introduced in §3.1 itself
rather than only in §3.1.3) and surfaced deviation (4) above, which had not been
stated anywhere: Yee et al. hold Δt fixed, and this benchmark holds the CFL
fixed, which is exactly the confound gate 2 is built to avoid.

The PDF itself is **not committed** — it is a third-party copyrighted paper. The
URL and the sha256 are committed instead, so the check is repeatable.

## 2. What is run

| gate | configuration | parallelism |
|---|---|---|
| **1 — order** | ladder 32², 64², 128², 256², 512²; one domain crossing (`t = 10`); L1 and L2 of (ρ − ρ_exact) and of s; combinations {1st-order, MUSCL+monotonized-central} × {HLLC, Rusanov}, plus MUSCL+minmod with HLLC as a diagnostic; SSP-RK3; CFL 0.4 at **every** level | serial, periodic |
| **2 — long-time** | 50 domain crossings (`t = 500`) at 64², 128² and 256²; peak \|ω\|, peak density deficit `1 − min ρ`, and `⟨ρ s⟩` sampled at every crossing; **both** MUSCL+MC+HLLC and 1st-order HLLC at **all three** resolutions, so the dissipation contrast is available at every rung; **CFL 0.4 held fixed across resolutions**. The two 256² runs are capped short of 50 crossings (26 and 47) — see the WITHHELD note in §4 | serial, periodic |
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

That is **checkable, not asserted**, and the check is one command. Commit
`8078063` is the one that added `config.toml`, before any case had been run;
every band, the CFL, the ladder and both tolerances are byte-identical to it
today:

```bash
diff <(git show 8078063:examples/bench_vortex_order/config.toml \
         | grep -E "band|cfl|rel_tol|crossings|levels|ratio|residual") \
     <(grep -E "band|cfl|rel_tol|crossings|levels|ratio|residual" \
         examples/bench_vortex_order/config.toml)
# -> no output, exit 0, re-run 2026-12-05
```

So "no band was widened" is not a promise about intent; it is a diff that is
empty, across every commit on this branch including two merges of `main` and
three re-runs of the whole matrix.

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

All numbers below were produced on the Mac minis (`aarch64-apple-darwin`, Apple
M6, release build) through `mac-run`; the host of every job is the first line of
its log under [`results/log/`](results/log/). The per-level and per-crossing data
are the CSVs in [`results/`](results/): `sweep.py --verdict` reapplies every band
to them with no compute (and recomputes the least-squares fit independently of
the binary, failing on a disagreement), `sweep.py --tables` regenerates the two
equal-crossing tables below, and `sweep.py --plot` regenerates the three figures
— all three stages from the CSVs alone.

Every number here was re-measured on the tree this branch actually lands on,
across two merges of `main` totalling 201 commits; see §7 for what moved (nothing)
and what was not re-measured twice (three of the five order ladders, and the two
256² long-time runs).

**Headline: 2 of the 4 gated combinations in gate 1 FAIL, the first-order
contrast in gate 2 FAILs at *both* mesh doublings, and MUSCL FAILs gate 3
outright. 12 gated points are not PASS. No band was widened.**

The three results worth carrying away, in order of how much they should change
what the repo does:

1. **MUSCL + monotonized-central + HLLC is genuinely second-order on smooth
   flow** (gate 1: 1.956 / 2.000 / 2.078 / 2.146) and carries a vortex a very
   long way (gate 2: 78 % of peak vorticity after 50 crossings at 128²). The
   repo's *default* limiter is `Minmod`, which is measured here at 1.67 — so the
   second-order claim belongs to `MonotonizedCentral` by name, not to "the MUSCL
   path".
2. **MUSCL is not rank-count invariant** (gate 3): at 128² on 8 ranks its density
   error is **7.3× its own serial value**, because `cfd_solver` drops to first
   order on every rank-partition seam. A production MUSCL run on many ranks is
   not getting the accuracy result 1 measured, and no other gate in this repo
   would have caught it.
3. **The first-order path's long-time dissipation does not converge under
   refinement at all** between 64² and 256² (gate 2): three **complete
   50-crossing** runs spanning a 4× refinement give per-crossing vorticity decay
   rates of 8.9999e-02, 9.2249e-02 and 9.0849e-02 — agreeing to **2.5 %**.
   Refining it buys nothing for a flow that has to be carried any distance.

### Gate 1 — MUSCL+HLLC passes everything; both first-order rows fail, and that failure is the result

**Gate 1: L1 density error per level**

| combination | N=32 | N=64 | N=128 | N=256 | N=512 | steps at 512 |
|---|---|---|---|---|---|---|
| `first-hllc` | 2.1869e-02 | 1.8088e-02 | 1.3273e-02 | 8.5493e-03 | 4.9652e-03 | 6993 |
| `first-rusanov` | 2.6903e-02 | 2.4550e-02 | 2.0729e-02 | 1.5674e-02 | 1.0392e-02 | 6886 |
| `muscl-mc-hllc` | 7.0854e-03 | 1.8945e-03 | 4.1258e-04 | 1.2083e-04 | 3.1958e-05 | 7083 |
| `muscl-mc-rusanov` | 1.1097e-02 | 3.7078e-03 | 1.1475e-03 | 3.6837e-04 | 1.0889e-04 | 7082 |
| `muscl-minmod-hllc` | 1.2293e-02 | 5.1587e-03 | 1.6097e-03 | 4.5246e-04 | 1.2846e-04 | 7081 |

**Gate 1: fitted orders (all four metrics)**

| combination | metric | fitted order | lsq residual | monotone | band | verdict |
|---|---|---|---|---|---|---|
| `first-hllc` | `rho_l1` | 0.5359 | 0.1001 | true | 0.8..1.25 | **FAIL** |
| `first-hllc` | `rho_l2` | 0.5191 | 0.1100 | true | 0.8..1.25 | **FAIL** |
| `first-hllc` | `s_l1` | 0.4143 | 0.0970 | true | 0.8..1.25 | **FAIL** |
| `first-hllc` | `s_l2` | 0.2309 | 0.1194 | false | 0.8..1.25 | **FAIL** |
| `first-rusanov` | `rho_l1` | 0.3392 | 0.0899 | true | 0.8..1.25 | **FAIL** |
| `first-rusanov` | `rho_l2` | 0.3025 | 0.0969 | true | 0.8..1.25 | **FAIL** |
| `first-rusanov` | `s_l1` | 0.2312 | 0.0765 | true | 0.8..1.25 | **FAIL** |
| `first-rusanov` | `s_l2` | -0.0682 | 0.1019 | false | 0.8..1.25 | **FAIL** |
| `muscl-mc-hllc` | `rho_l1` | 1.9556 | 0.0600 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-hllc` | `rho_l2` | 2.0002 | 0.0336 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-hllc` | `s_l1` | 2.0781 | 0.0347 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-hllc` | `s_l2` | 2.1459 | 0.0529 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-rusanov` | `rho_l1` | 1.6674 | 0.0279 | true | 1.7..2.25 | **FAIL** |
| `muscl-mc-rusanov` | `rho_l2` | 1.8065 | 0.0858 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-rusanov` | `s_l1` | 1.9795 | 0.0890 | true | 1.7..2.25 | **PASS** |
| `muscl-mc-rusanov` | `s_l2` | 1.9844 | 0.1305 | true | 1.7..2.25 | **PASS** |
| `muscl-minmod-hllc` | `rho_l1` | 1.6672 | 0.1145 | true | — (diagnostic) | **DIAGNOSTIC** |
| `muscl-minmod-hllc` | `rho_l2` | 1.6861 | 0.0675 | true | — (diagnostic) | **DIAGNOSTIC** |
| `muscl-minmod-hllc` | `s_l1` | 1.3969 | 0.1357 | true | — (diagnostic) | **DIAGNOSTIC** |
| `muscl-minmod-hllc` | `s_l2` | 1.3422 | 0.1598 | true | — (diagnostic) | **DIAGNOSTIC** |

**Gate 1: successive-pair orders, L1(rho)**

| combination | 32->64 | 64->128 | 128->256 | 256->512 |
|---|---|---|---|---|
| `first-hllc` | 0.27 | 0.45 | 0.63 | 0.78 |
| `first-rusanov` | 0.13 | 0.24 | 0.40 | 0.59 |
| `muscl-mc-hllc` | 1.90 | 2.20 | 1.77 | 1.92 |
| `muscl-mc-rusanov` | 1.58 | 1.69 | 1.64 | 1.76 |
| `muscl-minmod-hllc` | 1.25 | 1.68 | 1.83 | 1.82 |

**MUSCL + monotonized-central + HLLC: PASS on all four metrics.** Fitted orders
1.956 (L1 ρ), 2.000 (L2 ρ), 2.078 (L1 s), 2.146 (L2 s), with fit residuals
0.033–0.091 and successive-pair orders that never leave 1.77–2.31. This is the
combination the repo should be using on smooth flow, and it is genuinely
second-order over the whole 16× refinement range.

**MUSCL + monotonized-central + Rusanov: FAIL on one metric of four**, L1(ρ) at
**1.667** against a lower band edge of 1.70 — a miss of 0.033. Its L2(ρ) (1.807)
and both entropy orders (1.980, 1.984) pass, and its pair orders sit at
1.58–1.76 rather than climbing to 2. The reading is that Rusanov's larger
dissipation is still a visible part of the L1 error at these resolutions, so the
fitted L1 slope is pulled below the formal order. The band stays where it was
pre-stated; this is recorded as a FAIL, not as "near enough".

**First-order Godunov: FAIL on all four metrics, for both fluxes** — 0.536 /
0.519 / 0.414 / 0.231 for HLLC and 0.339 / 0.303 / 0.231 / −0.068 for Rusanov,
with the entropy L2 norm not even monotone in either case. **This is not a
wiring bug, and the benchmark says why.**

The L1 norm of the exact vortex's *own* density perturbation over this box is
**1.7583e-2** (L2 6.7950e-2), computed from the Yee1999 formulas on a 4096²
quadrature. That is the level at which a density error stops being a
discretization error and starts meaning "the vortex is gone". After one domain
crossing the first-order rows sit *on* it: `first-rusanov` is at 1.53× that norm
at 32² and still at 0.59× at 512²; `first-hllc` at 1.24× and 0.28×. The red
dash-dot line on the convergence plot is that level. Meanwhile the successive-pair
order climbs steadily with refinement (0.27 → 0.45 → 0.63 → 0.78 for
`first-hllc`), which is what a scheme leaving a dissipation-dominated regime
looks like: the asymptotic range begins somewhere past 512², not inside the
ladder.

The same ladder at **a tenth of a crossing** (`t = 1`) recovers first order,
with pair orders climbing to 0.96:

**Gate 1: the same ladder at 0.1 crossings (diagnostic, not gated)**

| combination | order L1(rho) | lsq residual |
|---|---|---|
| `first-hllc` | 0.9081 | 0.0264 |
| `first-rusanov` | 0.8441 | 0.0466 |
| `muscl-mc-hllc` | 2.1344 | 0.0272 |

That 0.908 is also, to two digits, the 0.911 that
[`examples/isentropic_vortex`](../isentropic_vortex/README.md) records for the
same scheme — not a reproduction of it (that case uses mean flow (0.5, 0.5),
transmissive sides and grids 40–320), but independent agreement from a different
set-up that the first-order path *is* first-order over a short advection.

Stated in full rather than cherry-picked: at `t = 1` the first-order rows pass
the density norms (0.908 / 0.913 for HLLC, 0.844 / 0.837 for Rusanov) but still
miss on the entropy norms (HLLC `s_l2` 0.794; Rusanov `s_l1` 0.737, `s_l2`
0.630). The entropy error is the slowest of the four to enter its asymptotic
range in every first-order run on this problem, at both times. MUSCL+MC+HLLC
passes all four at `t = 1` as well (2.134 / 2.093 / 2.200 / 2.084). Full rows
are in `results/order_fit_*-short.csv` and are printed by `sweep.py --verdict`.

So the statement this gate earns is sharper than "the first-order path is
first-order accurate":

> The first-order path is first-order accurate over a short advection, and is
> **not** first-order accurate over a full domain crossing on any grid between
> 32² and 512², because by then its own dissipation has removed most of what
> refinement was supposed to converge.

For a plume or a bow-shock wake that has to be *carried* any distance, the
first-order flux is not an option at these resolutions, and refining it is not a
cheap fix: 16× more cells per side bought `first-rusanov` a factor of 2.6 in L1.

Two further observations, recorded rather than gated:

- **Entropy fails harder than density** in every first-order row, and `s_l2` is
  not monotone. Entropy is produced at the vortex core and then advected and
  smeared; it is the first diagnostic to go, and it is the one a
  shock-layer/wake calculation most needs to trust.
- **MUSCL + minmod** (diagnostic, never gated) lands at 1.667 / 1.686 / 1.397 /
  1.342 — below 2, exactly as `cfd_solver`'s own documentation predicts, because
  minmod zeros the slope at every smooth extremum. A claim that "the MUSCL path
  is second order" is therefore true only of the monotonized-central limiter,
  which is why this benchmark gates `MonotonizedCentral` by name and the repo's
  default (`Minmod`) is not second order on smooth flow.

### Gate 2 — how much vortex survives a long advection

**Gate 2: long-time dissipation summary** (each row over the crossings it
actually reached; see the WITHHELD note and the equal-crossing tables below,
which are what the comparisons are made on)

| combination | N | crossings run | peak \|ω\| kept | core depth kept | λ_ω / crossing | λ_deficit / crossing | entropy production |
|---|---|---|---|---|---|---|---|
| `first-hllc` | 64 | 50 | 1.11% | 5.08% | 8.9999e-02 | 5.9604e-02 | 1.0501e-02 |
| `first-hllc` | 128 | 50 | 0.99% | 4.68% | 9.2249e-02 | 6.1229e-02 | 1.0486e-02 |
| `first-hllc` | 256 | **50** | 1.06% | 4.76% | 9.0849e-02 | 6.0918e-02 | 1.0487e-02 |
| `muscl-mc-hllc` | 64 | 50 | 21.99% | 22.21% | 3.0296e-02 | 3.0089e-02 | 8.1628e-03 |
| `muscl-mc-hllc` | 128 | 50 | 78.23% | 72.60% | 4.9099e-03 | 6.4041e-03 | 3.7411e-03 |
| `muscl-mc-hllc` | 256 | 28 (**WITHHELD** past this) | 104.83% | 98.40% | -1.6839e-03 | 5.7438e-04 | 5.9743e-04 |

**This is the quantitative answer to "how much plume or wake can this solver
carry".** With MUSCL+MC+HLLC at 128² — 12.8 cells per vortex core radius — the
vortex still has **78 % of its peak vorticity and 73 % of its core depth after 50
domain crossings** (500 time units, 5× longer than Yee et al.'s longest run).
Halve the resolution to 64² and that collapses to 22 % and 22 %. Double it to
256² and, 28 crossings in, the vortex is **essentially undamaged**: 98.4 % of its
core depth, and a centred-difference peak \|ω\| still reading 104.8 % of its
t = 0 value — i.e. below what that diagnostic can resolve as decay at all.

The first-order flux is in a different regime entirely: **about 1 % of its peak
vorticity and 5 % of its core depth survive at every one of the three
resolutions.** The vortex is destroyed within about five crossings whether there
are 64, 128 or 256 cells per side (the near-vertical blue curves in the plot).

#### The two gated ratios, and the one that FAILs

A per-crossing decay rate is only comparable between two grids at the **same
crossing count** — λ over 50 crossings and λ over 26 are not the same quantity,
because the vortex decays non-exponentially. `sweep.py --verdict` therefore
reports every pair at the largest crossing count both members reached, and both
tables below are at such a count.

Both tables are **regenerated, not transcribed**: `sweep.py --tables` emits them
as markdown from `results/*.csv` alone, with the same definitions `--verdict`
gates on (`λ_X(n) = −ln(X(n)/X(0))/n`, `kept = X(n)/X(0)`,
`entropy = ⟨ρs⟩(n) − ⟨ρs⟩(0)`), and no compute. They were hand-transcribed until
2026-12-05, which made them the one place in this benchmark where a number could
drift from the data without anything noticing — every other number in the
write-up is in a CSV, in the verdict log, or derived from one of those at
generate time by [`bench.toml`](bench.toml). (The generator's first run
reproduced the hand-written tables cell for cell, so nothing here changed
meaning; the point is that from now on it cannot.)

**first-order HLLC, compared at a common 50 crossings** — and here all three
resolutions ran the *full* 50, so this is not an equal-crossing truncation of
anything:

| N | peak \|ω\| kept | core depth kept | λ_ω / crossing | λ_deficit / crossing | cumulative entropy production |
|---|---|---|---|---|---|
| 64 | 1.11% | 5.08% | 8.9999e-02 | 5.9604e-02 | 1.0501e-02 |
| 128 | 0.99% | 4.68% | 9.2249e-02 | 6.1229e-02 | 1.0486e-02 |
| 256 | 1.06% | 4.76% | 9.0849e-02 | 6.0918e-02 | 1.0487e-02 |

Those three λ_ω values agree to **2.5 %** across a **4× refinement**, over a
complete 50-crossing run at every rung. The ratios the band is applied to are
λ_ω(64)/λ_ω(128) = **0.976** and λ_ω(128)/λ_ω(256) = **1.015**
(λ_deficit: 0.973 and 1.005) against a required **≥ 2.5** per mesh doubling.
Both are recorded **FAIL**.

This is the sharpest result in the whole benchmark, and the extra resolution is
what makes it sharp. Two grids agreeing could be a coincidence of two badly
chosen rungs; three grids spanning 4× that agree to 2 % cannot. The statement
this earns is:

> The first-order path's long-time dissipation **does not converge under mesh
> refinement at all** in the range 64²–256². Refining it does not make it carry
> a vortex further; it only makes it destroy the vortex at the same rate using
> more cells.

The mechanism is the same saturation gate 1 found, seen through a different
diagnostic: a scheme that has already destroyed the vortex within five crossings
cannot destroy it less by being refined. **Cumulative entropy production says the
same thing from the other side** — 1.0501e-02, 1.0486e-02, 1.0487e-02 at the
three resolutions, identical to four digits. The total entropy produced has
stopped being a property of the scheme's dissipation *rate* and become a property
of the vortex's own entropy content: all of it is eventually converted, whatever
the grid. That is the opposite of the converging-dissipation behaviour the band
was written to detect.

**MUSCL + MC + HLLC, compared at a common 28 crossings** (the furthest 256²
reached):

| N | peak \|ω\| kept | core depth kept | λ_ω / crossing | λ_deficit / crossing | cumulative entropy production |
|---|---|---|---|---|---|
| 64 | 38.85% | 37.67% | 3.3764e-02 | 3.4870e-02 | 6.7569e-03 |
| 128 | 98.35% | 88.05% | 5.9327e-04 | 4.5437e-03 | 2.4344e-03 |
| 256 | 104.83% | 98.40% | -1.6839e-03 | 5.7438e-04 | 5.9743e-04 |

Here the dissipation *does* converge, fast: λ_deficit falls by **7.67×** from 64²
to 128² and by **7.91×** from 128² to 256², both comfortably past the ≥ 2.5 band
and both faster than the 4× a formally second-order scheme would give. λ_ω falls
by 56.9× from 64² to 128² and then goes **negative** at 256², which the gate
records as "no measurable decay" rather than as a number — see the diagnostic
caveat below. Entropy production falls 6.757e-3 → 2.434e-3 → 5.974e-4 over the
same interval, i.e. by 2.78× then 4.07×, and is positive everywhere.

So both gated `muscl-mc-hllc` ratios **PASS**, and both `first-hllc` ratios
**FAIL**. The pre-stated band was not moved to achieve either.

No run went non-physical: ρ > 0 and p > 0 at every sampled crossing, at every
resolution, for both schemes.

#### WITHHELD: the last crossings of the 256² MUSCL run

**The first-order 256² case is now complete.** It ran the full **50 of 50**
crossings in 5952 s on mini-1 under a 6600 s cap, so every number in the
first-order comparison above is a complete 50-crossing run at all three
resolutions, and that FAIL no longer has a shortfall attached to it at all.
(It reached 47 of 50 under the earlier 5400 s cap; the only thing that changed
is the cap.)

**One case is still short: `muscl-mc-hllc` at 256² reached 28 of 50** (up from
26), stopped by its declared 6600 s wall-clock cap rather than by anything going
wrong. It wrote its CSV after every crossing, so what it reached is complete data
and not a truncated file.

The reason is cost, and it is worth stating as a number because it is a fact
about this solver rather than about this benchmark. Measured on a Mac mini
(Apple M6, `aarch64-apple-darwin`, release, single-threaded), one crossing at
256² costs:

| combination | s / crossing | 50 crossings |
|---|---|---|
| `first-hllc` | **119** (5952 s / 50) | **1.7 h** — *run, complete* |
| `muscl-mc-hllc` | **236** (6614 s / 28) | **3.3 h** — *WITHHELD past 28* |

A long-time advection **cannot be split** across ranks or cores the way the
order ladder can: it is one sequential time integration, 50 crossings deep. So
3.3 h is 3.3 h of wall clock on one core, which does not fit in a 3 h goal
budget alongside two other gates — that, and nothing else, is why this row is
WITHHELD. `sweep.py`'s case matrix carries the measured costs as its 256² caps,
and the one outstanding run is a single command:

```bash
examples/bench_vortex_order/sweep.py --run --only g2-muscl256 --cap 16000
examples/bench_vortex_order/sweep.py --verdict && \
examples/bench_vortex_order/sweep.py --tables   # the README tables, regenerated
```

What the shortfall does and does not cost:

- **It costs nothing for the comparisons.** Each is made at a crossing count
  every member of the pair reached (50 and 28 above), so no capped run is
  compared against a complete one.
- **It costs the `first-hllc` FAIL nothing, and now costs it nothing in the
  literal sense**: that case is complete, so its three λ_ω values — 8.9999e-02,
  9.2249e-02, 9.0849e-02 — are three complete 50-crossing runs spanning a 4×
  refinement and agreeing to 2.5 %. The earlier 47-crossing version of this
  table said the same thing one crossing count short; the conclusion did not
  depend on the last three crossings, and now it does not have to.
- **It does cost the `muscl-mc-hllc` 256² row its headline number.** "98.4 % of
  the core depth survives 28 crossings" is a weaker claim than the 50-crossing
  one, and because MUSCL's decay is *not* flat, it cannot be extrapolated. The
  128² curve lost 15 further percentage points of core depth between crossing 28
  and 50 (88.05 % → 72.60 %), so the 256² figure at 50 crossings will be lower
  than 98.4 % by an unknown amount. A follow-up goal is proposed to run it out.
- **It leaves λ_ω(256) degenerate.** At 28 crossings the centred-difference peak
  \|ω\| at 256² is still *above* its t = 0 value, so λ_ω is negative and the
  gated λ_ω ratio passes by the "no measurable decay" rule rather than on a
  measured number. That is why λ_deficit — which is positive and
  well-conditioned at every resolution — is reported beside it, and why the
  7.91× figure above is quoted from λ_deficit. Carrying 256² further is what
  would turn that into a real measurement; the previous attempt stopped at 7
  crossings and this one reaches 26, which moved λ_ω(256) from -3.15e-03 to
  -1.74e-03 — toward zero, but not yet through it.

A caveat on the vorticity diagnostic itself: centred differences on the discrete
field can read a peak \|ω\| a few per cent *above* its t = 0 value for many
crossings before decaying (104.6 % at 256², 97.3 % at 128² at crossing 26). That
is a property of the diagnostic and of the initial projection — the t = 0
reference is itself a centred difference of a projected field, not the analytic
peak — and not a physical spin-up. The entropy curve, which has no such freedom,
rises monotonically from zero throughout at every resolution.

### Gate 3 — first-order is rank-invariant to a reduction-order tolerance; **MUSCL is not**

**Gate 3: L1 density error at 128² vs rank count**

| combination | np | L1(rho), 17 digits | IEEE-754 bits | rel. dev. from np=1 |
|---|---|---|---|---|
| `first-hllc` | 1 | 2.45859770837039433e-03 | `0x3f64240d980c0dba` | 0.000e+00 |
| `first-hllc` | 2 | 2.45859770837038175e-03 | `0x3f64240d980c0d9d` | 5.115e-15 |
| `first-hllc` | 4 | 2.45859770837039563e-03 | `0x3f64240d980c0dbd` | 5.292e-16 |
| `first-hllc` | 8 | 2.45859770837038782e-03 | `0x3f64240d980c0dab` | 2.646e-15 |
| `muscl-mc-hllc` | 1 | 8.45426275743978628e-05 | `0x3f16298f483e3ec6` | 0.000e+00 |
| `muscl-mc-hllc` | 2 | 4.10843661915940119e-04 | `0x3f3aecd017798287` | 3.860e+00 |
| `muscl-mc-hllc` | 4 | 5.29208476667405938e-04 | `0x3f4157528cce8519` | 5.260e+00 |
| `muscl-mc-hllc` | 8 | 6.18548904866183190e-04 | `0x3f4444c3a89fce2b` | 6.316e+00 |

Band: max relative deviation ≤ 1e-12. `first-hllc` **PASS** (5.115e-15, not bitwise — the four bit patterns differ). `muscl-mc-hllc` **FAIL** (6.316, i.e. 7.3× the serial error at 8 ranks).

**Reproduced bitwise after the solver changed under it.** This branch was merged
up to a `main` that had meanwhile landed a new conservative viscous energy flux
and the test-harness MPI gate in `cfd_solver`, so every number above was
originally produced against a different solver than the one in the tree. Gate 3
was re-run at np = 1, 2, 4 and 8 after the merge and all eight L1 values came
back **bit-identical** — the same eight IEEE-754 patterns in the table, not
merely equal to tolerance
([`results/log/g3c.log`](results/log/g3c.log), diffed against
`results/ranks_np*.csv`). Gates 1 and 2 are inviscid and so cannot be reached by
a viscous-flux change, but that is an argument; gate 3's bitwise reproduction is
evidence.

**Done twice.** A second merge brought 35 further commits of `main`, including a
new `cfd_solver/src/positivity.rs` and a residual writer, and gate 3 was re-run
again: still the same eight bit patterns
([`results/log/g3d.log`](results/log/g3d.log)). Across both merges the workspace
builds `--locked` and `cargo test --release --workspace` goes from **89 passed /
0 failed** to **117 passed / 0 failed** as `main` added tests, with no failures
at either point
([`results/log/post_merge_build_and_tests.log`](results/log/post_merge_build_and_tests.log),
[`results/log/post_merge2_build_and_tests.log`](results/log/post_merge2_build_and_tests.log)).

**First-order HLLC: PASS, and explicitly *not* bitwise.** The four rank counts
agree to a maximum relative deviation of **5.115e-15** — about 23 ULP at this
magnitude, and more than two orders inside the declared 1e-12 band — but the four IEEE-754
bit patterns differ, in the last two or three mantissa bits. The cause is the
reduction and nothing else: the global L1 is a sum of per-rank partial sums,
floating-point addition is not associative, and the partition sets the summation
order. The timestep cannot contribute (it comes from an `all_reduce_min_f64`,
and min is exact and order-independent), and the per-cell updates see
bit-identical halo data. **So, plainly: rank-count invariant to a
reduction-order tolerance, not bitwise.** A bitwise claim would need a
deterministic (fixed-order or compensated) reduction, which `grass_mpi` does not
offer.

**MUSCL + monotonized-central: FAIL, by a factor of 7.3, and this is a property
of the shipped scheme rather than of this benchmark.**
`cfd_solver::muscl_flux_system` reconstructs a face's far side only when
`mesh.is_local_cell(f.other)` holds, and `compute_slopes_system` zeroes the
slopes of every non-local cell. A face on a rank-partition seam therefore gets a
MUSCL-reconstructed left state and a *cell-average* right state: it is
first-order there, and one-sidedly so. More ranks means more seam, and the error
grows monotonically with rank count — 8.454e-5 serial, then 4.108e-4, 5.292e-4,
6.185e-4 at np = 2, 4, 8. (The growth is sub-linear in the number of seams,
because only the seams the vortex actually crosses contribute.)

`cfd_solver` documents this degradation qualitatively, on `MusclSlopes`. What
this gate adds is its **size** on a problem whose answer is known: at 128² on 8
ranks the MUSCL path's density error is **7.3× its own serial value**, which has
given back about a quarter of the distance to the first-order error. A
production MUSCL run on many ranks is therefore not getting the second-order
accuracy gate 1 measured — and no existing gate in this repo would have noticed.

The fix is out of scope here and is not attempted: it needs slopes for the first
halo layer, which means either exchanging slopes or computing them on the
two-deep halo that `ng = 2` already allocates. A follow-up goal is proposed.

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
   run here. This is stated as a limit, not resolved. It does, however, make the
   `first-hllc` non-convergence in §4 a statement about the *scheme*: with CFL
   fixed, dt fell by 4× across that ladder along with h, and the decay rate still
   did not move, so the flat rate cannot be blamed on an independently chosen
   timestep.
3. **Gate 2 has no independent reference.** Yee et al. stop at 10 crossings of
   this box. The 50-crossing numbers are self-consistency only.
4. **Neither 256² long-time run reached 50 crossings** (26 for MUSCL, 47 for
   first-order; §4 states the cost that stopped them and what it does and does
   not cost). The consequence that matters: the `muscl-mc-hllc` 256² row is a
   26-crossing number, MUSCL's decay is *not* flat in time, so that row cannot
   be extrapolated to 50 — the 128² curve lost a further 12 points of core depth
   between crossing 26 and 50. And because peak \|ω\| at 256² is still above its
   t = 0 discrete value at crossing 26, the gated λ_ω ratio for the 128²→256²
   pair passes on the "no measurable decay" rule rather than on a measured decay
   rate; the λ_deficit ratio (7.91×) is the one carrying real information there.
   A long-time advection is one sequential time integration and cannot be split
   across ranks or cores, so this is a wall-clock limit, not a parallelism one.
5. **Gate 3 is not periodic and therefore not the same problem as gates 1–2.**
   It uses transmissive sides because FIELD cannot rank-wrap a periodic halo.
   The rank-invariance statement is about the solver's decomposition, not about
   the periodic problem.
6. **Gate 3's MUSCL failure is a property of the scheme, not of MPI.**
   `cfd_solver::muscl_flux_system` reconstructs a face's far side only when
   `is_local_cell(other)`, and `compute_slopes_system` zeroes the slopes of every
   non-local cell, so every face on a rank-partition seam drops to first order.
   That is a documented accuracy caveat in `cfd_solver`; this gate measures its
   size. It is not fixed here.
7. **Gate 3's verdict is taken from the CSVs, not from an exit status.** The
   binary sees exactly one rank count per process, so no single process can
   compare rank counts; `sweep.py --verdict` makes that comparison. (The binary
   does exit cleanly: `grass_mpi::finalize_mpi()` is called on every rank and
   `mpirun` returns 0 at np = 1, 2, 4 and 8 — omitting that call is what makes
   OpenMPI 5.0.11's `prterun` report "exited without calling finalize" and
   return nonzero, which is how this was found.)
8. **One mesh topology, no AMR, 2-D, inviscid.** Uniform Cartesian only. The
   p4est forest path has its own order test
   (`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`); this benchmark
   does not cover refinement seams, cut cells, or viscous walls.
9. **RETIRED 2026-12-05: the periodicity of Yee et al.'s own vortex runs was
   read from a scrambled OCR.** It no longer is. The sentence extracts cleanly
   from the NTRS copy of the same report and is now quoted verbatim in the
   boundaries row of §1; see the provenance note in §1 for the URL and the
   sha256 of the file it was read from. The entry is kept rather than deleted so
   that the weakness list records what was fixed and how, not just what is left.
   (Nothing in the three gates ever depended on it: the periodic square is this
   benchmark's own choice, declared as deviation (1).)
10. **Results are aarch64/macOS.** Every number was produced on the Mac minis
   (`aarch64-apple-darwin`, Apple M6); the host of each run is recorded in
   `results/log/`. Floating-point results can differ in the last bits from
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

# apply the pre-stated bands, regenerate the README's tables, then the plots
examples/bench_vortex_order/sweep.py --verdict        # exits 1 while any FAIL stands
examples/bench_vortex_order/sweep.py --tables         # section 4's tables, as markdown
examples/bench_vortex_order/sweep.py --plot           # needs matplotlib

# one expensive case on its own, with a bigger budget: this is how the two
# WITHHELD 256-squared long-time runs get carried to 50 crossings without
# re-running the other thirteen jobs
examples/bench_vortex_order/sweep.py --run --only g2-muscl256 --cap 16000
examples/bench_vortex_order/sweep.py --run --only g2-first256 --cap 9000
```

`--verdict` is pure post-processing of the committed CSVs and needs no compute,
but `--plot` needs `matplotlib`, which is not in elizabeth-hpc's system python:
run it as `~/.venvs/bench/bin/python3 examples/bench_vortex_order/sweep.py
--plot` (that is the interpreter the committed figures were produced with).

A single case, by hand:

```bash
cargo build --release --bin bench_vortex_order --features mpi_uniform
./target/release/bench_vortex_order order    examples/bench_vortex_order/config.toml --combo muscl-mc-hllc
./target/release/bench_vortex_order longtime examples/bench_vortex_order/config.toml --case muscl-mc-hllc@256 --max-secs 16000
./target/release/bench_vortex_order longtime examples/bench_vortex_order/config.toml --case first-hllc@256    --max-secs 9000
mpirun -np 4 ./target/release/bench_vortex_order ranks examples/bench_vortex_order/config.toml
```

`mpi_uniform` is a lighter feature than `mpi_backend`: the latter also pulls
`field_p4est`, which needs a p4est install and so cannot build on the Macs,
whereas gate 3 only needs `field_core`'s Cartesian rank decomposition.

Membership, references and bands for the whole set are declared in
[`validation/manifest.toml`](../../validation/manifest.toml);
[`examples/VALIDATION.md`](../VALIDATION.md) and
[`examples/VERIFICATION.md`](../VERIFICATION.md) are the indexes.

## 7. Re-verification across two merges of `main`, and what is red on `main`

This branch was parked while `main` advanced, and the gates were re-run rather
than re-asserted. Three trees are involved, and the distinction matters when
reading a number:

| tree | what it is | how far `main` had moved |
|---|---|---|
| **A** | the tree the committed numbers were first measured on | — |
| **B** | A + merge of `origin/main` @ `8b1269a` | **142 commits** |
| **C** | B + merge of `origin/main` @ `28a4242` | **23 more**, including `crates/cfd_boundary/src/lib.rs` +228/−41 ("Unblock periodic MPI in cfd_boundary"), which is the Periodic boundary gates 1 and 2 run on |
| **D** | C + merge of `origin/main` @ `961035e` — **the tree this branch lands as** | **36 more**, including a FIELD pin bump that added `x_edges` to `field_core::UniformMeshConfig` |

### What the re-runs found

**A → B moved no digit of any gate.** All fifteen cases were re-run on B and
every committed CSV compared field by field against A, by
[`results/log/merge_reverification.log`](results/log/merge_reverification.log):

> **26 files; 19 byte-identical, 7 same-numbers, 0 with a moved number or a
> different shape.**

The seven "same-numbers" files are the `order_fit_*.csv`, where every numeric
field matches to all 17 significant figures and the only difference is the
`band` field: the committed CSVs were written by a binary that emitted
`[0.8,1.25]`, whose comma shifted every CSV column after it, and this branch
fixed that to `0.8..1.25`. In detail:

* **Gate 1, all five ladders × five levels** (`order_levels_*.csv`) —
  byte-identical, so every one of the 20 fitted orders and 20 fit residuals is
  unchanged. The 512² rung, which costs ~31 min on its own, reproduces to the
  last printed digit: `muscl-mc-hllc` at N=512 gives `L1(rho)=3.195786e-5` on
  both trees.
* **Gate 2, all four completed long-time histories** (`first-hllc` and
  `muscl-mc-hllc` at 64² and 128², 50 crossings each — 204 rows of per-crossing
  diagnostics) — byte-identical.
* **Gate 3, all four rank counts** — byte-identical, so the MUSCL
  rank-dependence, the 5.115e-15 first-order deviation and the exact IEEE-754
  bit patterns of all eight L1 values are unchanged.
* **The 0.1-crossing diagnostic ladders** — byte-identical in `order_levels_*`,
  same-numbers in `order_fit_*`.
* **The three committed figures** regenerate from the re-run CSVs
  **byte-identically** — `git status` reports no change to any of the three
  PNGs after `sweep.py --plot`.

One caveat, so the table is not over-read: at the moment snapshot B was taken
the two 256² long-time runs were still in flight, so B's `longtime_*-256.csv`
were still A's copies and their "byte-identical" rows mean *same file*, not
*re-measured*. Those two runs are the one part of the matrix that was not
re-measured twice; see the provenance note at the end of this section.

**B → C was argued from the code, and then measured.** The argument first: the
`cfd_boundary` rewrite changes two things and neither can reach this benchmark.
The wrap routine's guard became `dims[axis] == 0 || wrapped_by_halo.axis(axis)`,
which on an undecomposed mesh still takes the `dims[axis] == 0` branch it always
took; and the validation that used to reject *any* periodic BC on a non-serial
mesh now returns `Ok` early for a serial one and otherwise rejects only axes the
halo plan does not wrap. Gates 1 and 2 are serial, and gate 3 uses transmissive
sides, so neither path is reached.

That is an argument about someone else's 228-line diff, so ten cases were re-run
on C as well — the ones that are cheap enough not to starve the two 256² jobs
still in flight, chosen to touch every gate:

> **26 files; 24 byte-identical, 0 same-numbers, 2 with a moved number or a
> different shape.**

The two that changed shape are the **256² long-time histories, and they changed
because they ran further**, not because a number moved: `ROW COUNT 50 -> 53` and
`29 -> 31`, i.e. first-order 256² went from 47 crossings to the full 50 and MUSCL
256² from 26 to 28, under a 6600 s cap instead of the earlier 5400 s one. They
are also the one pair that ran on **B**, not C — each takes hours, and they were
in flight while C's cases ran.

**18 of the 26 files were genuinely re-measured on C** and every one came back
byte-identical: gate 3's four rank CSVs, the four 64²/128² long-time histories,
and five order ladders (`first-hllc` and `muscl-mc-hllc` at all five levels, plus
all three 0.1-crossing diagnostic ladders) with their fits. The remaining six are
the *same files* — `first-rusanov`, `muscl-mc-rusanov` and `muscl-minmod-hllc`'s
full ladders, which each spend ~31 min on a 512² rung. Those three stand on B:
a tree 142 commits newer than the one they were first measured on and 23 commits
older than this one, with the 18 files around them as the evidence that those 23
commits are inert here.

**C → D caught a real break, which is the point of doing it.** main's third move
of the day bumped the FIELD pin, and `field_core::UniformMeshConfig` gained an
`x_edges` field. This benchmark builds that struct as a literal, so the merge
left the tree **not compiling at all** — `error[E0063]: missing field x_edges`,
on the workspace build *and* on the `bench_vortex_order` binary. A graded axis
takes an explicit edge array and an axis with none is uniform, so `x_edges: None`
is the mesh this benchmark has always built; but that is an argument about a
field someone else added, so four cases were re-run on D — gate 3 at all four
rank counts, the 0.1-crossing first-order ladder, and both 64² long-time
histories:

> **all eight re-measured files byte-identical; 0 moved numbers.**

Worth recording about *how* that break was found: the first verification run
reported `BUILD_RC=0` while the build was failing, because the command was
`cargo build ... | tail -3; echo $?` — which reports **`tail`'s** status, not
cargo's. The compiler errors were right there in the output. Every exit code in
[`post_merge4_final_tree_mac.log`](results/log/post_merge4_final_tree_mac.log) is
now captured directly from the command, not through a pipe.

### The CI gates, re-run on the final tree

Raw queue output for all six jobs is committed at
[`results/log/post_merge3_ci_gates.log`](results/log/post_merge3_ci_gates.log);
the final tree's own build/test run is
[`results/log/post_merge4_final_tree_mac.log`](results/log/post_merge4_final_tree_mac.log).

| gate | result on C | whose |
|---|---|---|
| `cargo build --locked --workspace --all-targets`, plus both MPI binaries | **pass** on D (mini-2, `BUILD_RC=0` and `BIN_RC=0` captured directly) and on C (job 8142) | — |
| `cargo test --locked --workspace` (CI's exact command, elizabeth-hpc, `x86_64-unknown-linux-gnu`) | **pass** (job 8223), **223 passed / 0 failed / 3 ignored over 58 test binaries** — full log at [`results/log/post_merge3_workspace_tests_linux.log`](results/log/post_merge3_workspace_tests_linux.log) | — |
| `cargo test --release --workspace` (mini-2, `aarch64-apple-darwin`) | **pass on D**, **284 passed / 0 failed / 3 ignored over 62 test binaries** (`TEST_RC=0`). The counts grow with each merge because `main` keeps adding tests: 215/56 on B, 223/58 on C, 284/62 on D | — |
| `cargo +1.96.1 clippy --locked --bin bench_vortex_order --features mpi_uniform -- -D warnings …` | **pass** (job 8149) — this benchmark's own code is clean under the repo's pinned gate | — |
| `cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings …` (CI's exact command) | **FAILS** (job 8141) | **`main`'s.** `error: unused import: FvMesh` at `crates/cfd_boundary/src/lib.rs:683`, in a plain `#[cfg(test)] mod tests` of a crate with no features, so `--all-targets` always reaches it. That file is byte-identical here to `origin/main`. Excluding only that crate (job 8148) then fails on `examples/bench_oblique_shock/main.rs:1191` `unnecessary_cast`, ×2 — also byte-identical to `origin/main` |
| `python3 -I tools/registry.py check` (CI's exact command) | **FAILS** | **`main`'s**, four independent ways — see §8 |

So two CI gates are red on `origin/main` today, by five findings in four other
benchmarks, none of them this branch's and none of them fixable here without
asserting results this branch did not run. They are reported as follow-ups.

One thing that *was* this branch's, and is fixed: the second merge produced a
**duplicate `mpi_uniform` key** in the root `Cargo.toml`, because this branch
and `main` each invented a feature of that name while the branch was parked.
`cargo` refused to parse the manifest at all — every command exited 101 in under
a second — so nothing could have built. The two lists are reconciled as their
union minus `dep:grass_mpi`; the manifest carries the whole argument next to the
feature, including why the two branches' choices about `grass_mpi`'s optionality
are not independently composable.

## 8. How this benchmark reaches the generated index

`examples/VALIDATION.md` is no longer hand-written. It is generated by
[`tools/registry.py`](../../tools/registry.py) from a `bench.toml` fragment in
each benchmark's own directory, and every number a row quotes must be **read out
of that benchmark's committed result files at generate time** — a row may not
contain a typed number. This benchmark's fragment is
[`bench.toml`](bench.toml): three rows, one per `validation/manifest.toml`
entry, with every number and every PASS/FAIL word read by regex out of
[`results/log/verdict.txt`](results/log/verdict.txt), each read anchored with
`section` to one gate's block of that file.

Two consequences are worth stating, because they are what make the row
trustworthy rather than decorative:

* **The verdict log is an output of the gate, not a transcript.**
  `sweep.py --verdict` writes `results/log/verdict.txt` itself (through a tee)
  and ends with a machine-readable `OVERALL PASS|FAIL`. It used to be a shell
  redirection someone had to remember to repeat — that is the "second source of
  truth that silently drifts" `registry.py` exists to remove.
* **The gated ledger is counted, not claimed.** "7 of 16 gated points PASS" in
  the rendered row is `registry.py` counting the 16 status words it read. The
  table cannot disagree with the gate, and a gate that stops printing a
  quantity makes the generator exit non-zero instead of keeping the old number.

Gate 1's section headers carry a `# ` prefix for the same reason: `log_slice`
anchors on `"\n# ── "`, and the gated ladder and the ungated 0.1-crossing
diagnostic ladder print the *same* combination and metric names, so an
unsectioned regex for `first-hllc rho_l1` matches both ladders, resolves to two
different values, and is — correctly — fatal.

One `quote` per row is **not** fully derived, on the record, so
`registry.py check --require-json` reports all three rows as not JSON-backed,
which is true: this benchmark commits CSVs and a verdict log, not a result
JSON. Gate 1's quote is the saturation level `1.7583e-2`, a numpy quadrature of
the Yee1999 formulas computed by `--plot`; `--verdict` is deliberately
numpy-free so that it runs on the Macs' system python, which has no numpy.

### The generated index cannot currently be regenerated, and that is not this benchmark's doing

`python3 tools/registry.py index` exits 2 on this tree, and on `origin/main`
itself, for two reasons that both predate this branch and both live in other
benchmarks' directories:

1. `examples/bench_prandtl_meyer/` is a `bench_*` directory with **no
   `bench.toml`**, which the generator treats as fatal ("a benchmark with no
   bench.toml registry fragment, so the index would not know it exists").
2. `examples/bench_sedov_blast/bench.toml` reads a band from
   `sweep.py:BANDS.G5_energy_drift`, and that key is **not in** its `BANDS`
   dict — the keys are `G1_front_cells`, `G1b_order_min`,
   `G1_contour_cells_superseded`, `G1b_contour_order_min_superseded`,
   `G2_order_min`, `G2b_l1_rho_over_rho2`, `G2b_l1_p_over_p2`, `G3_asym_floor`,
   `G3_asym_cells`, `G5_eps`, `G5_K_cells`, `G5_K_steps`,
   `G5_absolute_superseded`, `G6_l1_ratio_max`.

Both files are byte-identical here to `origin/main`
(`git diff origin/main HEAD -- examples/bench_sedov_blast` is empty), and CI
runs `python3 -I tools/registry.py check` (`.github/workflows/ci.yml`), so that
check is **red on `main` today**. Neither is this benchmark's to fix, and
fixing another benchmark's index row would mean asserting a result this branch
did not run — so they are reported as follow-ups instead.

This benchmark's fragment was therefore proved against the committed tree by
driving `registry.py`'s own resolver over this one fragment
(`load_manifest` + `row_text`, no reimplementation), which renders all three
rows and exits 0. The moment either blocker above clears, `registry.py index`
emits these rows with no further change here. Until then the evidence lives in
`validation/manifest.toml` and in
[`examples/VERIFICATION.md`](../VERIFICATION.md#smooth-flow-order-long-time-dissipation-and-rank-invariance-bench_vortex_order),
both of which are hand-maintained and both of which carry all three gates.
