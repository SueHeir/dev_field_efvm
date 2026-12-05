# `bench_mms_order` — formal order of accuracy by the method of manufactured solutions

**Evidence tier: Analytical.** The reference is an exact, analytically
differentiated solution of the equations the solver discretizes, not an
experiment and not another code.

**What this gate proves that no existing gate does.** It measures the *observed
order of accuracy* of the compressible finite-volume solver — in density,
momentum and energy, in the L1, L2 and L∞ norms, over a five-level grid ladder —
against the formal order of its schemes, with an analytic volumetric source term
forcing every term in the equations. Before this:

| existing gate | what it pins | what it leaves unverified |
|---|---|---|
| `poisson_mms` | manufactured solution for the **Poisson** operator | the entire compressible Euler/Navier–Stokes flux and viscous assembly |
| `isentropic_vortex_convergence` / `..._muscl_convergence` | fitted L1 **density** order on one exact solution of the *homogeneous* Euler equations | every source-term path; the viscous operator; L2/L∞; momentum and energy; whether the rate has reached its asymptotic range |
| `periodic_advected_pulse` | fitted L1 order of a 1st-order contact wave | 2nd order; viscous; AMR; order under MPI |
| `bench_verification` (concurrent goal) | free-stream preservation, conservation, rank invariance | observed order — these are all *consistency* checks, not order-of-accuracy checks |
| `p4est_multirank` | cross-rank ghosts, global mass, coarse/fine closure | order of accuracy across a refinement jump or under decomposition |

An exact solution of the homogeneous equations cannot exercise a source-term
path at all, and — Roy's own example — cannot exercise a term it happens to
annihilate. A manufactured solution can, and must: *"solutions should also be
chosen that are sufficiently general so as to exercise all terms in the
governing equations"* (Roy2004MMS §3.2).

## Headline result

Seven gated paths, bands declared before the run (`bands.toml`) and recomputed
independently from the committed CSVs by `sweep.py`. **One PASS, six FAIL** —
and the FAILs are the useful part, because each is attributed rather than
excused.

| path | observed order | verdict | what it means |
|---|---|---|---|
| `ns-hllc1` | **0.984–1.000** interior, \|Δp\| ≤ 0.015 | **PASS** | the 1st-order viscous path is cleanly 1st order, in every variable and norm |
| `ns-muscl2` | **1.70–2.08** interior, \|Δp\| ≤ 0.095 | **FAIL** (full-domain seam, and one interior L∞ by 0.003) | the interior viscous scheme **is** 2nd order; the seam is worse than the declared fallback allowed |
| `euler-muscl2` | 1.73–1.84 L1/L2; L∞ ≈ 0.9–1.2 | **FAIL** (L∞) | integral orders near 2; pointwise max error only ≈1st order |
| `euler-hllc1` | ≈0.79, still climbing | **FAIL** | **a defect in this benchmark**, not the solver: the ladder never reaches its asymptotic range (weakness 4) |
| `euler-muscl2-forest` np=1/2/4 | 1.137 / 1.007 / 0.929 (L1 ρ) | **FAIL** | capped at ≈1 by the **Dirichlet boundary**, not by the 2:1 jump — see the control below |
| rank invariance of the order | L1/L2 within 0.25; L∞ up to 1.298 | **FAIL** (L∞) | integral orders survive decomposition; pointwise orders do not |

What a reader should take away before the detail: **the solver's interior
second-order claim is confirmed on the viscous path** — `ns-muscl2` reaches
1.70–2.08 in the interior with \|Δp\| ≤ 0.095, i.e. a rate that has settled, and
`ns-hllc1` is cleanly first order at 0.984–1.000. Those two numbers are the
positive result of this gate, and they only exist because the first run of this
benchmark **failed** and the failure was tracked to a wrong source term rather
than explained away (see the next section — it is the most instructive part of
this page). The remaining FAILs are attributed, not excused: `euler-muscl2`
reaches L1/L2 1.73–1.84 but only ≈1 in L∞; `euler-hllc1` never reaches its
asymptotic range; the forest ladder is capped at ≈1 by its boundary treatment;
and the full-domain viscous norms degrade at the periodic seam. No band was
moved to make anything pass, and no FAIL was reinterpreted as a pass.

## The viscous source term was wrong — how this gate's first run failed, and what fixed it

This is the most instructive thing on this page. It was found by **re-running
the committed ladder against the committed tree** rather than by inspection, and
it is now **fixed**: the numbers above come from the corrected source. The
history is kept here because the defect is the kind that makes a verification
gate lie in the reassuring direction.

`mms.rs` subtracts, as "the viscous RHS the solver will add":

```text
momentum:  μ∇²u,  μ∇²v
energy:    u·μ∇²u + v·μ∇²v + κ∇²T
```

`cfd_solver::viscous_face_flux` actually assembles the **full compressible
Newtonian stress tensor**:

```text
τ_ij = μ(∂u_i/∂x_j + ∂u_j/∂x_i) − (2/3)μ δ_ij ∇·u
energy flux = τ·u − q,   q = −κ∇T
```

so the operator the source must cancel is `∇·τ = μ(∇²u_i + (1/3)∂_i(∇·u))` on
momentum and `u·(∇·τ) + τ:∇u + κ∇²T` on energy. The manufactured solution has
`∇·u ≠ 0`, so the dilatational term, the cross-derivative shear terms and the
dissipation function `τ:∇u` were all non-zero and all **missing from the
source**. A source that does not cancel the operator leaves a residual that does
not vanish under refinement, and that is precisely what the ladder measured:
`ns-muscl2`'s interior order came out at **0.010** — the error essentially flat
across a 16× refinement — and `ns-hllc1` at 0.45–0.87.

**The fix.** `Case::viscous_terms` now evaluates `∇·τ` and `τ:∇u` in closed form
for constant `μ`, which needed one new derivative on the field type
(`Primitive::dxy`, since `∂_i(∇·u)` couples `∂²u/∂x∂y` and `∂²v/∂x∂y` — a term
that is non-zero only because of Roy's cross term). With that, `ns-hllc1`
PASSes at 0.984–1.000 and `ns-muscl2`'s interior reaches 1.70–2.08.

**Why the unit test did not catch it.**
`navier_stokes_source_matches_divergence_minus_viscous` checks `mms.rs`'s source
against `mms.rs`'s *own* finite-differenced model of the viscous operator. It is
a self-consistency check, so it passed happily while the assumed operator was
the wrong operator entirely. It has been rewritten to finite-difference the full
stress tensor, which is what validates the new derivation — but note the
residual gap: **nothing still compares the assumed operator against
`cfd_solver::viscous_face_flux` itself**, which is the check that would have
caught the original defect on day one. That cross-validation is a filed
follow-up, and until it exists this class of error can recur.

**What the code reading does establish, line by line.** Weaker than a test, but
not nothing, and recorded so a reviewer can check it in one place.
`cfd_solver::viscous_face_flux` builds, for a face with normal axis `n`:

```rust
stress[i] = mu_f * (g[i][n] + g[n][i]);      // tau_in = mu(du_i/dx_n + du_n/dx_i)
stress[n] -= (2.0 / 3.0) * mu_f * div_u;     //        - (2/3) mu delta_in div(u)
let heat = -kappa_f * (hi.t - lo.t) * inv_h; // q_n = -kappa dT/dx_n
let energy = stress[0] * u_f + stress[1] * v_f + stress[2] * w_f - heat;
```

so the face flux is `(tau·u)_n - q_n`, and it is a **flux**, differenced
conservatively by the update. Its divergence is therefore
`∇·(τ·u) + κ∇²T = u·(∇·τ) + τ:∇u + κ∇²T` — the dissipation function `τ:∇u` is
present *because* the form is conservative, not as a separate term someone had
to remember. That is what `Case::source` subtracts, so the two agree.

This is worth stating explicitly because the assumption cut the other way
earlier: `cfd_solver` previously carried a **non**-conservative viscous energy
term and no `τ:∇u`, and a conservative viscous energy flux landed on `main` on
2026-12-05. The numbers on this page are measured on top of that fix. The
sibling gate `bench_mms_viscous_operator`
(`auto/cfd-efvm-mms-viscous-operator-crossvalidation`, not yet on `main`) is the
goal that measures the shipped operator against the continuum directly, which is
the real closure of this gap; nothing here depends on its result.

### Provenance: what changed, and what was re-run

An earlier revision of this README reported `ns-hllc1` as a **PASS** at 0.988
with \|Δp\| = 0.011, and `ns-muscl2`'s interior as 2.00–2.20 — "the interior
scheme **is** 2nd order". Those numbers came from committed CSVs that **do not
reproduce against the committed tree**, and they have been replaced by numbers
that do. The re-run evidence:

| path | committed-vs-rerun worst relative error difference | reproduces? |
|---|---|---|
| `euler-hllc1` | **0.000e+00** (bit-identical) | yes |
| `euler-muscl2` | **0.000e+00** (bit-identical) | yes |
| `ns-hllc1` | 5.1e-01 | **no** |
| `ns-muscl2` | 1.6e+02 | **no** |

The two inviscid ladders reproduce **bit-for-bit**, so this is not
nondeterminism, host variation or thread count: four independent fresh runs of
`ns-hllc1` on mini-1 — including one pinned to a single thread — are
bit-identical to each other and all disagree with the committed file, and the
disagreement starts in `dt` itself at the coarsest level (`t_final` 2.05822657e-4
now against 2.05837912e-4 as committed), which is what a changed viscous
spectral radius in the CFL does. The committed viscous CSVs were therefore
produced against a different viscous operator than the one in this tree. The
Euler results are unaffected and stand as committed, and the viscous CSVs now in
`results/` come from the corrected source.

**The corrected viscous CSVs do reproduce, cross-host.** Both NS ladders were
re-run from scratch on **mini-2** — a different machine from the mini-1 that
produced the committed files — and both came back **bit-identical** to
`results/ns-hllc1.csv` and `results/ns-muscl2.csv` (`cmp` clean), with the same
PASS and FAIL verdicts. The three p4est forest rank counts were likewise re-run
on elizabeth-hpc and are **bit-identical** too, so **all seven** committed result
sets — four periodic uniform-mesh ladders and three forest rank counts — now
reproduce byte-for-byte against this tree, which is the check whose failure
forced the withdrawal in the first place. That re-run also re-derives the
MPI-coverage counters quoted below (4345 halo cells, 992 cross-rank coarse/fine
faces at np = 4) from the driver rather than from the earlier run. All seven
were then re-run **again** after this branch was rebased onto a `main` that had
advanced by six commits, two of them touching `cfd_solver` — because a
`main`-side CFL change is exactly what moved these numbers the first time — and
all seven are still bit-identical, with `cargo test --release --workspace` at
144 passed / 0 failed. Evidence and the exact commands are in
[`results/reproduction/README.md`](results/reproduction/README.md).

## Reference

> C. J. Roy, C. C. Nelson, T. M. Smith and C. C. Ober, **Verification of
> Euler/Navier–Stokes codes using the method of manufactured solutions**,
> *International Journal for Numerical Methods in Fluids* **44**(6):599–620
> (2004). DOI [10.1002/fld.660](https://doi.org/10.1002/fld.660).

The procedure is Roy's six steps (§3.2), the solution form is his Eq. (A1), the
constants are his Tables BI (supersonic Euler) and BII (subsonic
Navier–Stokes), the error norms are his Eq. (13), the observed order is his
Eq. (14), and the five-level ladder with refinement ratio r = 2 mirrors his
Table I. What fixes the solution form and the viscosity below is §3.2's
guidance, quoted exactly: *"Although the form of the manufactured solution is
somewhat arbitrary, it should be chosen to be smooth, infinitely differentiable
and realizable (i.e. solutions should be avoided which have negative densities,
pressures, temperatures, etc.). Solutions should also be chosen that are
sufficiently general so as to exercise all terms in the governing equations."*

The gloss *"need not be physical"* — true of MMS in general, since the
manufactured solution solves the *modified* equations and carries a source term
no real flow has — is **not Roy's wording** and is not presented here as such.
Roy's word is "arbitrary", and his three requirements are smooth, infinitely
differentiable and realizable. This benchmark meets all three.

## The manufactured solution

Each primitive variable is a mean plus three sine/cosine terms (Roy Eq. (A1)):

```text
rho(x,y) = rho_0 + rho_x·sin(2π n·x/L) + rho_y·cos(2π n·y/L) + rho_xy·cos(2π n·(x+y)/L)
  u(x,y) =   u_0 +   u_x·sin(...)      +   u_y·cos(...)      +   u_xy·cos(2π n·(x−y)/L)
  v(x,y) =   v_0 +   v_x·cos(...)      +   v_y·sin(...)      +   v_xy·cos(2π n·(x+y)/L)
  p(x,y) =   p_0 +   p_x·cos(...)      +   p_y·sin(...)      +   p_xy·sin(2π n·(x+y)/L)
```

with `L = 1 m`, `γ = 1.4`, `w ≡ 0`, `∂/∂z ≡ 0`. Constants are in
`mms.rs`; both cases are **realizable** in Roy's sense (ρ ≥ 0.67 kg/m³,
p ≥ 2.0e4 N/m² everywhere).

- **Euler case** — Roy Table BI amplitudes: ρ₀ = 1, u₀ = v₀ = 800 m/s,
  p₀ = 1e5 N/m². Supersonic everywhere (M ≈ 1.8–8.6).
- **Navier–Stokes case** — Roy Table BII amplitudes: ρ₀ = 1, u₀ = 70, v₀ = 90 m/s,
  p₀ = 1e5 N/m², and **μ = 10 N·s/m² held constant**, which is Roy's value and
  is chosen for his reason: *"in order to obtain a balance between convection
  and diffusion … By balancing these two terms, the possibility of a 'false
  positive' on the order of accuracy test is minimized"* (§2.2, §4.2). The
  measured domain-RMS ratios are **viscous/advective momentum = 1.358** and
  **diffusive/convective energy = 0.997** — asserted by
  `navier_stokes_balances_convection_and_diffusion`, so the viscous terms cannot
  quietly stop mattering.

### Three deliberate departures from Roy2004MMS, and why

1. **Exact periodicity.** Roy's arguments are `a_φ π x/L` and his cross term is
   `cos(a π x y/L²)`; neither is `L`-periodic. We keep his sine/cosine structure
   and amplitude scales but make every wavenumber an integer number of full
   periods over `L` and replace the `xy` cross term with the plane wave
   `fs(2π n (x ± y)/L)`. The primary ladder can then run with **periodic**
   boundaries, so the measured order is not contaminated by a boundary-condition
   treatment — the dominant confounder in Roy's own results, where *"the largest
   errors (+0.006% and −0.014%) occur at the top and right boundaries"*. The
   p4est repeat, which cannot be periodic, instead uses Roy's own choice: exact
   Dirichlet ghosts from the manufactured solution (his §2.4).
2. **Prandtl number 0.72, not 1.** `cfd_eos::thermal_conductivity` hard-codes
   `Pr = 0.72`. The source is differentiated through the code's own constant; a
   manufactured solution derived with a different constant would measure the
   wrong thing.
3. **No departure on the viscous operator — but there was one, and it was a
   mistake.** An earlier revision of this benchmark assumed the solver's viscous
   operator was a plain Laplacian (`μ∇²u`) and derived the source against that.
   It is not: `cfd_solver::viscous_face_flux` implements Roy's Eqs. (9)–(10) in
   full, so the dilatational term, the cross-derivative shear terms and the
   dissipation function `τ:∇u` were all missing from the source, and both NS
   ladders measured a residual that did not vanish under refinement.
   `Case::viscous_terms` now evaluates `∇·τ` and `τ:∇u` in closed form for
   constant `μ`, matching the solver, which is what the NS numbers above are
   measured against. The history is kept in "The viscous source term was wrong"
   above because it is the instructive part; the **residual** limitation is that
   the match between the assumed operator and `viscous_face_flux` is asserted by
   reading the code, not by a test (weakness 2).

### How the source term is derived and checked

The manufactured solution is **steady**, as Roy's are (*"the chosen manufactured
solutions were not functions of time"*), so

```text
S(x) = ∂F/∂x + ∂G/∂y − V(U)
```

with `F`, `G` the inviscid fluxes and `V` the solver's viscous operator. Roy
generated this with Mathematica; here the product and chain rules are applied by
hand to closed-form derivatives in `mms.rs`, and the result is checked **against
Richardson-extrapolated finite differences of the analytic flux vector** to
~1e-7 relative, component by component, for both cases
(`euler_source_matches_flux_divergence`,
`navier_stokes_source_matches_divergence_minus_viscous`). A wrong source is the
single most likely way this benchmark could lie, so it is tested independently
of the solver.

The source is evaluated **at the cell centroid**, which is the midpoint rule for
the cell average, accurate to O(h²). So it caps anything wired through this hook
at 2nd order — exactly the formal order under test, and a fact the band section
accounts for.

Roy makes the same choice in the same words (§4.1): *"For a given control
volume, the source terms were simply evaluated using the values at the
control-volume centroid."*

> **A withdrawn citation, itself withdrawn.** An earlier revision of this
> paragraph quoted exactly that sentence. The citation audit below then reported
> it **not in the paper** and deleted it from here and from the
> `VolumetricSource` doc comment in `cfd_solver`, as a fabrication.
>
> **The audit was wrong, and the citation is restored.** It searched a `pypdf`
> extraction for the sentence as one contiguous string. The sentence straddles a
> page break in the original, so the extracted text runs
> `... the source terms were` **`[copyright line] [p. 610 running head] [Figure 5
> caption]`** `simply evaluated using the values at the control-volume
> centroid.` No contiguous match exists, and the sentence is nonetheless Roy's,
> verbatim, inside §4.1 — which was also the section number originally cited.
> The withdrawal note further claimed Roy's codes are node-centred so the
> question "does not arise there in this form"; his sentence opens *"For a given
> control volume"*, so it does.
>
> The lesson is about the audit method, not this sentence: **a whole-sentence
> search over naive PDF text extraction produces false accusations of
> fabrication.** Page furniture interleaves across breaks, and this paper's
> extraction also renders ligatures as glyph names (`in/FFnitely`,
> `di/VTerentiable`, `su/SOciently`, `veri/FFed`). Of the five quotations
> re-tested in this pass — the centroid sentence, the realizable sentence,
> "exercise all terms", "options that are not exercised … are not verified" and
> the six-step list — **four fail a literal whitespace-normalized search while
> being verbatim correct**; only the six-step list matches literally. The audit
> table now records the normalized-fragment method that resolves all of them.

The midpoint rule would stand on the reasoning above with no citation at all;
the citation is kept because it is real.

### How the solution is advanced

Roy marches to a converged steady state in pseudo-time. An explicit
single-level solver cannot do that affordably here: the slowest mode of a
periodic upwind operator relaxes in O(1/h) flow-through times, so driving the
residual to machine zero costs O(N⁴). Instead, the manufactured solution is used
as the **initial condition** and the solver marches a **fixed physical end
time** `T` identical across the ladder, with `dt` from the CFL condition
(so `dt ∝ h` inviscid, `dt ∝ h²` viscous).

This measures the same order, and the README states why rather than asserting
it. The error obeys `δ(T) = ∫₀ᵀ e^{L_h(T−s)}(−τ) ds` where `τ` is the
truncation error; for every mode the contribution is bounded by
`min(T, 1/|λ|)·|τ|`, and both limits are `O(h^p)` — `T·τ` for slowly-relaxing
modes and `L_h⁻¹τ` (the steady discretization error) for quickly-relaxing ones.
Because the exact solution is steady, the time-integration error is itself
`O(h^p·dt^q)` and cannot set the rate. The reported
`final residual / initial residual` column shows how far each level actually
relaxed.

## Declared acceptance bands (written before the run)

The bands live in [`bands.toml`](bands.toml) and are read by *both* the Rust
driver and `sweep.py`, which recomputes the verdict independently from the
emitted CSVs. A band chosen after seeing the numbers verifies nothing, so they
were committed first.

**This page used to tell you to check that with `git log`, and that no longer
works — so here is the honest version.** The branch was squashed from 16 commits
to one to resolve a rebase, which collapsed exactly the history those commands
read. Run them on the published branch and `bands.toml` and the first result CSV
both report the *same single commit*, which proves nothing either way. The three
commands are therefore withdrawn rather than left standing as a check that
silently stopped working.

What was actually measured, in the pre-squash history, before it was collapsed:

| pre-squash commit | what it contained |
|---|---|
| `fc5974e` — the branch's **first** bench commit | `bands.toml` (128 lines), the drivers, `mms.rs`, `sweep.py`, the README. **No `results/` directory at all.** |
| `8760b6f` — *"run the ladder, and record what it actually found"* | the first four result CSVs (`euler-hllc1`, `euler-muscl2`, `ns-hllc1`, `ns-muscl2`) |

and `bands.toml` is **byte-identical** between `fc5974e` and this commit — the
same blob, `0f0b0f64ca44ad6a14578327f3c83efaa38e644f`, so it was never
reformatted, let alone re-centred, across all 16 commits. Those two commit ids
are recorded here for the record, but a reviewer **cannot verify them**: they
exist only in the author's local reflog and were never pushed. Treat the table
above as a statement of what happened, not as evidence.

**The check a reviewer can actually run** is structural rather than historical,
and it is the stronger of the two anyway:

```bash
# the bands are a declarative file, not a literal buried in whichever code
# computes the verdict -- and both the Rust driver and sweep.py read this file
grep -rn 'bands.toml' examples/bench_mms_order/
python3 examples/bench_mms_order/sweep.py --no-run   # re-derives every verdict; exits 1
```

`sweep.py --no-run` recomputes all 132 gated checks from the committed CSVs
against this file and reports **58 of them failing, and 6 of the 7 paths FAIL**.
That is the load-bearing point: a band set reverse-engineered from the results
would not have been left in a state where it fails six of seven paths, misses a
1.70 floor by 0.003, and fails `euler-muscl2`'s L∞ on the asymptotic-range test
rather than on the band. Bands fitted to the answer produce passes; these
produce a mostly-red gate that nobody massaged.

Every gated check requires three things, not one:

1. the error falls **monotonically** under refinement;
2. the observed order on the **finest pair** (Roy Eq. (14)) lies inside the band;
3. the **asymptotic-range check**: `|p_finest − p_second_finest| ≤ asym_tol`.
   A single refinement pair cannot distinguish a converged rate from one still
   drifting, which is why Roy plots observed order against `h` across the whole
   ladder (his Fig. 8) rather than quoting one pair. The whole-ladder
   least-squares fit is reported alongside but not gated — on a five-level ladder
   it averages the non-asymptotic coarse rungs into the answer.

| path | scheme | formal order | region | L1 | L2 | L∞ | asym_tol |
|---|---|---|---|---|---|---|---|
| `euler-hllc1` | 1st-order HLLC + forward Euler, periodic | 1 | full & interior | [0.85, 1.25] | [0.85, 1.25] | [0.85, 1.25] | 0.20 |
| `euler-muscl2` | MUSCL (monotonized-central) + SSP-RK3, periodic | 2 | interior | [1.70, 2.30] | [1.70, 2.30] | [1.70, 2.30] | 0.25 |
| `euler-muscl2` | — | 2 | full | [1.70, 2.30] | [1.30, 2.30] | [0.80, 2.30] | 0.25 |
| `ns-hllc1` | NS (μ = 10) 1st-order HLLC + forward Euler, periodic | 1 | full & interior | [0.85, 1.25] | [0.85, 1.25] | [0.85, 1.25] | 0.20 |
| `ns-muscl2` | NS (μ = 10) MUSCL + SSP-RK3, periodic | 2 | interior | [1.70, 2.30] | [1.70, 2.30] | [1.70, 2.30] | 0.25 |
| `ns-muscl2` | — | 2 | full | [1.70, 2.30] | [1.30, 2.30] | [0.80, 2.30] | 0.25 |
| `euler-muscl2-forest` | MUSCL + SSP-RK3, p4est 2:1 jump, exact-Dirichlet, np = 1/2/4 | 2 | full | [1.50, 2.30] | [1.00, 2.30] | [0.50, 2.30] | 0.40 |

Plus **rank invariance of the observed order**: for the forest path,
`|p(np) − p(np=1)| ≤ 0.25` on the finest pair, for np = 2 and 4, every variable
and norm.

### Why the MUSCL bands are not 2.0 in every norm

They are relaxed **for a structural reason that is documented in the solver**,
not to make a number pass. Two features of the implementation are first-order on
codimension-1 sets of cells:

- `muscl_flux_system` deliberately does not reconstruct across a face carrying a
  `patch` ("Physical-boundary faces stay 1st-order" — the wall-ghost reflection
  would otherwise break the symmetry that zeroes the wall mass flux), and
  `field_core::UniformMesh` marks a *serial periodic* face as patched;
- `MusclSlopes` documents that the slope stencil treats neighbour cell-means as
  one cell-width apart, so at a 2:1 coarse/fine interface "it degrades toward
  1st-order".

A single first-order face leaves an `O(h)` flux error there. In a periodic
domain the two sides of that face receive equal and opposite residual errors, so
the resulting `O(h)` solution error stays local (it does not convect
downstream — conservation guarantees the cancellation), occupying a set of volume
fraction `O(h)`. Hence `L1 ~ h²` unchanged, `L2 ~ h^1.5`, `L∞ ~ h¹`. The `full`
bands encode exactly that prediction; the `interior` region (a fixed `L/8`
margin, so no gated cell's stencil touches a boundary face) is gated at the full
2.0 and is where the claim "the interior scheme is second-order" is actually
made. Falling outside these bands means something *other* than the known
fallback is wrong — which is the point of writing them down.

## Running it

```bash
source ~/projects/.build-env

# the four periodic uniform-mesh paths, four concurrent Mac jobs
python3 examples/bench_mms_order/sweep.py --mac

# or one path locally
cargo run --release -p dev_field_efvm --bin bench_mms_order -- --path euler-muscl2

# the p4est refinement-jump + MPI repeat (elizabeth-hpc only: no p4est on the Macs).
# field_p4est's build script needs a p4est install; on elizabeth-hpc:
export P4EST_PREFIX=/home/suehr/.local/p4est-validation
cargo build --release -p dev_field_efvm --bin bench_mms_order_forest --features mpi_backend
for np in 1 2 4; do mpirun -np $np target/release/bench_mms_order_forest; done

# the attribution control: same driver, same exact-Dirichlet BCs, NO 2:1 jump.
# Diagnostic only — always exits 0, and no band is gated on it.
for np in 1 4; do mpirun -np $np target/release/bench_mms_order_forest --uniform \
    --out-dir examples/bench_mms_order/results/control; done

# source-term derivation checks (fast, no solver involved)
cargo test --bin bench_mms_order -- --nocapture

# replot + re-verdict from the committed CSVs
python3 examples/bench_mms_order/sweep.py --no-run
```

Both drivers exit non-zero when a declared band is missed, and so does
`sweep.py`.

### What `sweep.py --no-run` writes, and why `results/gate.json` exists

`--no-run` touches no solver. It reads the committed ladder CSVs, recomputes
every observed order, every asymptotic-range check and every verdict, and
writes four things:

| artefact | what it is |
|---|---|
| `plots/validation.png`, `plots/order_by_check.png` | the committed figures |
| the `BEGIN GENERATED` block below | the measured tables in this README |
| `results/gate.json` | the same verdicts, machine-readable |

`results/gate.json` is there for `tools/registry.py`, which generates
`examples/VALIDATION.md` from one `bench.toml` per benchmark and whose whole
point is that a row's numbers are **read out of** a committed result file at
generate time instead of typed into the fragment — so a gate that drifts turns
the index red by itself instead of leaving a stale number in a table. The CSVs
hold *errors*; the orders and the PASS/FAIL words are *derived*, so the derived
file is where a generator can find them. Every number in this gate's
`VALIDATION.md` row is an aggregate over `gate.json` (`min`/`max`/`count` with
filters), including the two tallies and the verdict word: nothing in
`bench.toml` is a retyped number, and `registry.py check --require-json` reports
this row as fully JSON-backed rather than transcribed.

It is a **view** of the CSVs, not a second source of truth: delete it, run
`sweep.py --no-run`, and it comes back identical from the committed ladders.

**Known, pre-existing: the index cannot be regenerated on `main` right now.**
`python3 tools/registry.py index` is fatal on `main` itself, for two reasons in
*other* benchmarks' fragments — `examples/bench_prandtl_meyer/` has no
`bench.toml` at all, and `examples/bench_stokes_first/bench.toml` quotes
`"70 of 71"` where its README now says `71 of 71`. Both are merge-order
collisions between concurrent goals and neither is this benchmark's to fix, so
the committed `examples/VALIDATION.md` here carries **only** this gate's row,
added without regenerating the rest of the file (which the generator would also
dedupe — `main`'s copy has `bench_stokes_first`, `bench_sedov_blast` and
`bench_oblique_shock` listed twice each). The row text was produced by
`registry.py index` itself, with those two unrelated gaps scaffolded out
locally, and is byte-for-byte what will regenerate once they are fixed; the
fragment and the `run_by_run_sh` membership bookkeeping are already green
(`registry.py check` exits 0 under that scaffold). Fixing the three index
defects is filed as a follow-up.

<!-- BEGIN GENERATED: regenerate with `python3 examples/bench_mms_order/sweep.py --no-run` -->

![observed order of accuracy](plots/validation.png)

![every gated check against its declared band](plots/order_by_check.png)

### Measured result

| path | ranks | region | variable | norm | observed order (finest pair) | previous pair | \|Δp\| | whole-ladder fit | declared band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| `euler-hllc1` | 1 | full | `rho` | L1 | 0.805 | 0.696 | 0.109 | 0.608 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho` | L2 | 0.801 | 0.707 | 0.094 | 0.631 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho` | LINF | 0.786 | 0.665 | 0.121 | 0.555 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_e` | L1 | 0.845 | 0.766 | 0.079 | 0.703 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_e` | L2 | 0.848 | 0.774 | 0.074 | 0.717 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_e` | LINF | 0.792 | 0.694 | 0.098 | 0.706 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_u` | L1 | 0.824 | 0.714 | 0.110 | 0.639 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_u` | L2 | 0.815 | 0.724 | 0.091 | 0.655 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_u` | LINF | 0.784 | 0.675 | 0.110 | 0.587 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_v` | L1 | 0.790 | 0.677 | 0.113 | 0.634 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_v` | L2 | 0.794 | 0.705 | 0.089 | 0.649 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | full | `rho_v` | LINF | 0.766 | 0.691 | 0.075 | 0.632 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho` | L1 | 0.788 | 0.685 | 0.103 | 0.612 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho` | L2 | 0.786 | 0.688 | 0.098 | 0.644 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho` | LINF | 0.735 | 0.544 | 0.191 | 0.604 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_e` | L1 | 0.826 | 0.737 | 0.090 | 0.690 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_e` | L2 | 0.832 | 0.748 | 0.083 | 0.708 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_e` | LINF | 0.800 | 0.878 | 0.078 | 0.796 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_u` | L1 | 0.820 | 0.716 | 0.105 | 0.650 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_u` | L2 | 0.808 | 0.716 | 0.092 | 0.666 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_u` | LINF | 0.722 | 0.622 | 0.100 | 0.668 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_v` | L1 | 0.760 | 0.636 | 0.124 | 0.634 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_v` | L2 | 0.765 | 0.658 | 0.107 | 0.646 | [0.85, 1.25] | **FAIL** |
| `euler-hllc1` | 1 | interior | `rho_v` | LINF | 0.653 | 0.744 | 0.091 | 0.706 | [0.85, 1.25] | **FAIL** |
| `euler-muscl2` | 1 | full | `rho` | L1 | 1.831 | 1.902 | 0.071 | 1.827 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho` | L2 | 1.729 | 1.846 | 0.118 | 1.761 | [1.30, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho` | LINF | 1.230 | 1.513 | 0.283 | 1.394 | [0.80, 2.30] | **FAIL** |
| `euler-muscl2` | 1 | full | `rho_e` | L1 | 1.820 | 1.893 | 0.073 | 1.837 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_e` | L2 | 1.630 | 1.751 | 0.121 | 1.700 | [1.30, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_e` | LINF | 1.001 | 0.985 | 0.016 | 1.000 | [0.80, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_u` | L1 | 1.837 | 1.916 | 0.079 | 1.835 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_u` | L2 | 1.678 | 1.797 | 0.118 | 1.728 | [1.30, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_u` | LINF | 1.139 | 1.178 | 0.039 | 1.237 | [0.80, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_v` | L1 | 1.804 | 1.869 | 0.065 | 1.797 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_v` | L2 | 1.686 | 1.781 | 0.096 | 1.717 | [1.30, 2.30] | **PASS** |
| `euler-muscl2` | 1 | full | `rho_v` | LINF | 1.022 | 1.274 | 0.252 | 1.216 | [0.80, 2.30] | **FAIL** |
| `euler-muscl2` | 1 | interior | `rho` | L1 | 1.795 | 1.704 | 0.092 | 1.751 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho` | L2 | 1.742 | 1.593 | 0.149 | 1.707 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho` | LINF | 0.991 | 1.268 | 0.278 | 1.377 | [1.70, 2.30] | **FAIL** |
| `euler-muscl2` | 1 | interior | `rho_e` | L1 | 1.776 | 1.728 | 0.049 | 1.781 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_e` | L2 | 1.725 | 1.644 | 0.081 | 1.742 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_e` | LINF | 1.130 | 1.554 | 0.423 | 1.473 | [1.70, 2.30] | **FAIL** |
| `euler-muscl2` | 1 | interior | `rho_u` | L1 | 1.800 | 1.742 | 0.058 | 1.780 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_u` | L2 | 1.756 | 1.625 | 0.131 | 1.739 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_u` | LINF | 1.188 | 1.478 | 0.290 | 1.464 | [1.70, 2.30] | **FAIL** |
| `euler-muscl2` | 1 | interior | `rho_v` | L1 | 1.765 | 1.691 | 0.074 | 1.727 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_v` | L2 | 1.714 | 1.600 | 0.114 | 1.682 | [1.70, 2.30] | **PASS** |
| `euler-muscl2` | 1 | interior | `rho_v` | LINF | 0.909 | 1.351 | 0.441 | 1.365 | [1.70, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho` | L1 | 1.137 | 1.171 | 0.034 | 1.041 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho` | L2 | 1.055 | 1.151 | 0.096 | 1.009 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho` | LINF | 1.623 | 0.783 | 0.840 | 0.924 | [0.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho_e` | L1 | 1.236 | 1.261 | 0.025 | 1.207 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho_e` | L2 | 1.215 | 1.298 | 0.083 | 1.185 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho_e` | LINF | 1.377 | 1.361 | 0.016 | 1.015 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho_u` | L1 | 1.130 | 1.183 | 0.053 | 1.055 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho_u` | L2 | 1.078 | 1.196 | 0.118 | 1.051 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho_u` | LINF | 1.020 | 1.200 | 0.179 | 0.886 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho_v` | L1 | 1.282 | 1.301 | 0.019 | 1.200 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 1 | full | `rho_v` | L2 | 1.254 | 1.374 | 0.120 | 1.190 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 1 | full | `rho_v` | LINF | 1.823 | 0.781 | 1.041 | 1.078 | [0.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho` | L1 | 1.007 | 1.020 | 0.012 | 0.923 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho` | L2 | 1.022 | 1.096 | 0.075 | 0.963 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho` | LINF | 1.130 | 1.604 | 0.473 | 1.125 | [0.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho_e` | L1 | 1.028 | 1.042 | 0.014 | 1.010 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho_e` | L2 | 1.054 | 1.127 | 0.072 | 1.020 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho_e` | LINF | 1.357 | 1.380 | 0.023 | 1.117 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho_u` | L1 | 1.007 | 1.048 | 0.041 | 0.962 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho_u` | L2 | 1.023 | 1.117 | 0.094 | 0.986 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho_u` | LINF | 1.020 | 1.280 | 0.260 | 0.984 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho_v` | L1 | 1.037 | 1.044 | 0.007 | 0.981 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 2 | full | `rho_v` | L2 | 1.069 | 1.157 | 0.088 | 1.019 | [1.00, 2.30] | **PASS** |
| `euler-muscl2-forest` | 2 | full | `rho_v` | LINF | 1.389 | 1.573 | 0.184 | 1.204 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 4 | full | `rho` | L1 | 0.929 | 1.006 | 0.077 | 0.886 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho` | L2 | 0.947 | 1.052 | 0.104 | 0.916 | [1.00, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho` | LINF | 0.712 | 1.086 | 0.374 | 0.672 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 4 | full | `rho_e` | L1 | 0.978 | 1.029 | 0.051 | 0.983 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_e` | L2 | 0.970 | 1.080 | 0.111 | 0.957 | [1.00, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_e` | LINF | 0.555 | 1.108 | 0.553 | 0.630 | [0.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_u` | L1 | 0.966 | 1.031 | 0.065 | 0.935 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_u` | L2 | 0.970 | 1.085 | 0.115 | 0.945 | [1.00, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_u` | LINF | 0.778 | 1.018 | 0.240 | 0.654 | [0.50, 2.30] | **PASS** |
| `euler-muscl2-forest` | 4 | full | `rho_v` | L1 | 0.936 | 1.032 | 0.096 | 0.935 | [1.50, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_v` | L2 | 0.940 | 1.090 | 0.150 | 0.941 | [1.00, 2.30] | **FAIL** |
| `euler-muscl2-forest` | 4 | full | `rho_v` | LINF | 0.525 | 1.182 | 0.657 | 0.690 | [0.50, 2.30] | **FAIL** |
| `ns-hllc1` | 1 | full | `rho` | L1 | 0.988 | 0.977 | 0.011 | 0.966 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho` | L2 | 0.988 | 0.977 | 0.011 | 0.966 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho` | LINF | 0.991 | 0.982 | 0.009 | 0.968 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_e` | L1 | 0.988 | 0.977 | 0.011 | 0.966 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_e` | L2 | 0.987 | 0.976 | 0.012 | 0.963 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_e` | LINF | 0.984 | 0.969 | 0.015 | 0.950 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_u` | L1 | 1.002 | 1.006 | 0.004 | 1.020 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_u` | L2 | 1.002 | 1.005 | 0.003 | 1.018 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_u` | LINF | 0.997 | 0.998 | 0.000 | 1.003 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_v` | L1 | 0.997 | 0.995 | 0.002 | 1.000 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_v` | L2 | 0.996 | 0.995 | 0.002 | 1.000 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | full | `rho_v` | LINF | 0.997 | 0.995 | 0.002 | 0.999 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho` | L1 | 0.986 | 0.974 | 0.012 | 0.960 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho` | L2 | 0.986 | 0.974 | 0.012 | 0.960 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho` | LINF | 0.984 | 0.970 | 0.014 | 0.956 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_e` | L1 | 0.986 | 0.974 | 0.012 | 0.961 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_e` | L2 | 0.986 | 0.973 | 0.013 | 0.960 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_e` | LINF | 0.984 | 0.969 | 0.015 | 0.950 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_u` | L1 | 1.000 | 1.002 | 0.002 | 1.015 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_u` | L2 | 1.000 | 1.002 | 0.002 | 1.014 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_u` | LINF | 0.997 | 0.998 | 0.000 | 1.003 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_v` | L1 | 0.997 | 0.995 | 0.002 | 1.001 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_v` | L2 | 0.996 | 0.994 | 0.002 | 0.999 | [0.85, 1.25] | **PASS** |
| `ns-hllc1` | 1 | interior | `rho_v` | LINF | 0.997 | 0.995 | 0.002 | 0.999 | [0.85, 1.25] | **PASS** |
| `ns-muscl2` | 1 | full | `rho` | L1 | 1.578 | 1.560 | 0.017 | 1.553 | [1.70, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho` | L2 | 1.205 | 1.143 | 0.063 | 1.126 | [1.30, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho` | LINF | 0.665 | 0.559 | 0.106 | 0.513 | [0.80, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho_e` | L1 | 1.644 | 1.681 | 0.037 | 1.680 | [1.70, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho_e` | L2 | 1.262 | 1.249 | 0.013 | 1.284 | [1.30, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho_e` | LINF | 0.802 | 0.755 | 0.047 | 0.776 | [0.80, 2.30] | **PASS** |
| `ns-muscl2` | 1 | full | `rho_u` | L1 | 1.589 | 1.699 | 0.110 | 1.737 | [1.70, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | full | `rho_u` | L2 | 1.324 | 1.379 | 0.055 | 1.435 | [1.30, 2.30] | **PASS** |
| `ns-muscl2` | 1 | full | `rho_u` | LINF | 0.863 | 0.875 | 0.011 | 0.885 | [0.80, 2.30] | **PASS** |
| `ns-muscl2` | 1 | full | `rho_v` | L1 | 1.700 | 1.793 | 0.092 | 1.768 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | full | `rho_v` | L2 | 1.394 | 1.453 | 0.059 | 1.435 | [1.30, 2.30] | **PASS** |
| `ns-muscl2` | 1 | full | `rho_v` | LINF | 0.965 | 0.981 | 0.016 | 0.913 | [0.80, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho` | L1 | 2.082 | 2.074 | 0.008 | 2.171 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho` | L2 | 2.047 | 2.047 | 0.000 | 2.145 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho` | LINF | 1.789 | 1.799 | 0.010 | 1.856 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_e` | L1 | 2.014 | 2.044 | 0.030 | 2.131 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_e` | L2 | 1.984 | 2.031 | 0.047 | 2.107 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_e` | LINF | 1.841 | 1.877 | 0.036 | 1.862 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_u` | L1 | 1.965 | 1.975 | 0.010 | 2.050 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_u` | L2 | 1.920 | 1.950 | 0.030 | 2.034 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_u` | LINF | 1.697 | 1.792 | 0.095 | 1.867 | [1.70, 2.30] | **FAIL** |
| `ns-muscl2` | 1 | interior | `rho_v` | L1 | 1.981 | 2.000 | 0.019 | 2.051 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_v` | L2 | 1.953 | 1.997 | 0.045 | 2.033 | [1.70, 2.30] | **PASS** |
| `ns-muscl2` | 1 | interior | `rho_v` | LINF | 1.873 | 1.949 | 0.076 | 1.855 | [1.70, 2.30] | **PASS** |

### Ladder detail (cells, steps, end time, residual relaxation)

| path | ranks | N | cells | steps | t_final [s] | final residual / initial |
|---|---|---|---|---|---|---|
| `euler-hllc1` | 1 | 16 | 256 | 156 | 1.2540e-03 | 2.944e-01 |
| `euler-hllc1` | 1 | 32 | 1024 | 311 | 1.2517e-03 | 5.604e-01 |
| `euler-hllc1` | 1 | 64 | 4096 | 621 | 1.2519e-03 | 8.555e-01 |
| `euler-hllc1` | 1 | 128 | 16384 | 1239 | 1.2506e-03 | 1.210e+00 |
| `euler-hllc1` | 1 | 256 | 65536 | 2476 | 1.2504e-03 | 1.559e+00 |
| `euler-muscl2` | 1 | 16 | 256 | 207 | 1.2522e-03 | 4.915e-01 |
| `euler-muscl2` | 1 | 32 | 1024 | 413 | 1.2515e-03 | 3.894e-01 |
| `euler-muscl2` | 1 | 64 | 4096 | 825 | 1.2503e-03 | 3.322e-01 |
| `euler-muscl2` | 1 | 128 | 16384 | 1651 | 1.2507e-03 | 1.592e-01 |
| `euler-muscl2` | 1 | 256 | 65536 | 3301 | 1.2503e-03 | 1.063e-01 |
| `euler-muscl2-forest` | 1 | 8 | 288 | 81 | 5.0575e-04 | 2.784e-01 |
| `euler-muscl2-forest` | 1 | 16 | 1152 | 161 | 5.0007e-04 | 1.805e-01 |
| `euler-muscl2-forest` | 1 | 32 | 4608 | 324 | 5.0044e-04 | 1.481e-01 |
| `euler-muscl2-forest` | 1 | 64 | 18432 | 650 | 5.0035e-04 | 2.290e-01 |
| `euler-muscl2-forest` | 1 | 128 | 73728 | 1302 | 5.0032e-04 | 1.146e-01 |
| `euler-muscl2-forest` | 2 | 8 | 288 | 81 | 5.0556e-04 | 2.626e-01 |
| `euler-muscl2-forest` | 2 | 16 | 1152 | 161 | 5.0006e-04 | 2.555e-01 |
| `euler-muscl2-forest` | 2 | 32 | 4608 | 324 | 5.0044e-04 | 1.755e-01 |
| `euler-muscl2-forest` | 2 | 64 | 18432 | 650 | 5.0035e-04 | 2.620e-01 |
| `euler-muscl2-forest` | 2 | 128 | 73728 | 1302 | 5.0032e-04 | 1.375e-01 |
| `euler-muscl2-forest` | 4 | 8 | 288 | 81 | 5.0471e-04 | 2.291e-01 |
| `euler-muscl2-forest` | 4 | 16 | 1152 | 162 | 5.0277e-04 | 2.274e-01 |
| `euler-muscl2-forest` | 4 | 32 | 4608 | 324 | 5.0003e-04 | 1.864e-01 |
| `euler-muscl2-forest` | 4 | 64 | 18432 | 650 | 5.0017e-04 | 1.879e-01 |
| `euler-muscl2-forest` | 4 | 128 | 73728 | 1302 | 5.0021e-04 | 1.427e-01 |
| `ns-hllc1` | 1 | 16 | 256 | 22 | 2.0584e-04 | 6.020e-01 |
| `ns-hllc1` | 1 | 32 | 1024 | 63 | 2.0238e-04 | 6.603e-01 |
| `ns-hllc1` | 1 | 64 | 4096 | 211 | 2.0029e-04 | 6.964e-01 |
| `ns-hllc1` | 1 | 128 | 16384 | 767 | 2.0007e-04 | 7.153e-01 |
| `ns-hllc1` | 1 | 256 | 65536 | 2916 | 2.0003e-04 | 7.253e-01 |
| `ns-muscl2` | 1 | 16 | 256 | 29 | 2.0390e-04 | 1.784e-01 |
| `ns-muscl2` | 1 | 32 | 1024 | 84 | 2.0114e-04 | 7.041e-02 |
| `ns-muscl2` | 1 | 64 | 4096 | 283 | 2.0059e-04 | 2.980e-02 |
| `ns-muscl2` | 1 | 128 | 16384 | 1026 | 2.0019e-04 | 1.690e-02 |
| `ns-muscl2` | 1 | 256 | 65536 | 3894 | 2.0005e-04 | 1.180e-02 |

### Rank invariance of the observed order (p4est forest)

| ranks | variable | norm | p | p at np=1 | \|Δ\| | tolerance | verdict |
|---|---|---|---|---|---|---|---|
| 2 | `rho` | L1 | 1.007 | 1.137 | 0.130 | 0.25 | **PASS** |
| 2 | `rho` | L2 | 1.022 | 1.055 | 0.033 | 0.25 | **PASS** |
| 2 | `rho` | LINF | 1.130 | 1.623 | 0.493 | 0.25 | **FAIL** |
| 2 | `rho_e` | L1 | 1.028 | 1.236 | 0.208 | 0.25 | **PASS** |
| 2 | `rho_e` | L2 | 1.054 | 1.215 | 0.161 | 0.25 | **PASS** |
| 2 | `rho_e` | LINF | 1.357 | 1.377 | 0.020 | 0.25 | **PASS** |
| 2 | `rho_u` | L1 | 1.007 | 1.130 | 0.123 | 0.25 | **PASS** |
| 2 | `rho_u` | L2 | 1.023 | 1.078 | 0.055 | 0.25 | **PASS** |
| 2 | `rho_u` | LINF | 1.020 | 1.020 | 0.000 | 0.25 | **PASS** |
| 2 | `rho_v` | L1 | 1.037 | 1.282 | 0.245 | 0.25 | **PASS** |
| 2 | `rho_v` | L2 | 1.069 | 1.254 | 0.185 | 0.25 | **PASS** |
| 2 | `rho_v` | LINF | 1.389 | 1.823 | 0.434 | 0.25 | **FAIL** |
| 4 | `rho` | L1 | 0.929 | 1.137 | 0.208 | 0.25 | **PASS** |
| 4 | `rho` | L2 | 0.947 | 1.055 | 0.107 | 0.25 | **PASS** |
| 4 | `rho` | LINF | 0.712 | 1.623 | 0.911 | 0.25 | **FAIL** |
| 4 | `rho_e` | L1 | 0.978 | 1.236 | 0.258 | 0.25 | **FAIL** |
| 4 | `rho_e` | L2 | 0.970 | 1.215 | 0.245 | 0.25 | **PASS** |
| 4 | `rho_e` | LINF | 0.555 | 1.377 | 0.823 | 0.25 | **FAIL** |
| 4 | `rho_u` | L1 | 0.966 | 1.130 | 0.164 | 0.25 | **PASS** |
| 4 | `rho_u` | L2 | 0.970 | 1.078 | 0.108 | 0.25 | **PASS** |
| 4 | `rho_u` | LINF | 0.778 | 1.020 | 0.242 | 0.25 | **PASS** |
| 4 | `rho_v` | L1 | 0.936 | 1.282 | 0.346 | 0.25 | **FAIL** |
| 4 | `rho_v` | L2 | 0.940 | 1.254 | 0.314 | 0.25 | **FAIL** |
| 4 | `rho_v` | LINF | 0.525 | 1.823 | 1.298 | 0.25 | **FAIL** |

### Per-path PASS/FAIL

- `euler-hllc1` — **FAIL**
- `euler-muscl2` — **FAIL**
- `euler-muscl2-forest (np=1)` — **FAIL**
- `euler-muscl2-forest (np=2)` — **FAIL**
- `euler-muscl2-forest (np=4)` — **FAIL**
- `ns-hllc1` — **PASS**
- `ns-muscl2` — **FAIL**
- rank-invariance of the observed order — **FAIL**

<!-- END GENERATED -->

## What the forest FAIL actually means: the attribution control

The forest path misses its declared band at every rank count — L1 density order
`1.137 / 1.007 / 0.929` at np = 1 / 2 / 4 against `[1.50, 2.30]`. The tempting
reading is *"the 2:1 refinement jump destroys second order"*. **That reading is
wrong**, and separating it from the alternative is why the `--uniform` control
exists.

The control reruns the **identical driver** — same exact-Dirichlet ghost fill,
same MUSCL + SSP-RK3 scheme, same end time, same five-level ladder, same
quadrature — on a p4est forest with the `grid.refine` call removed and *nothing
else changed*. The only difference between the two runs is the refinement jump,
so the difference in observed order is attributable to the jump alone.

| run | 2:1 jump? | np | L1(ρ) order, finest pair | L2(ρ) | L∞(ρ) |
|---|---|---|---|---|---|
| `euler-muscl2-forest` (gated) | yes | 1 | **1.137** | 1.055 | 1.623 |
| `euler-muscl2-forest-uniform-control` | **no** | 1 | **1.093** | 1.028 | 0.981 |
| `euler-muscl2-forest` (gated) | yes | 4 | 0.929 | 0.947 | 0.712 |
| `euler-muscl2-forest-uniform-control` | **no** | 4 | 0.985 | 1.015 | 1.011 |

The control is **also ≈1**. Removing the refinement jump entirely does not
recover second order — which is the decisive point. In the integral norms the two
runs are indistinguishable: at np = 1 the jump case is marginally *better*
(L1 1.137 vs 1.093), at np = 4 marginally worse (0.929 vs 0.985), both gaps
inside this ladder's level-to-level scatter (the `prev` column moves by as much
between rungs). Two conclusions, and they point in opposite directions:

1. **The 2:1 refinement jump is not what caps the order at ≈1 — in L1 and L2 the
   rate survives it.** This is the question the goal asked, and in the integral
   norms the answer on this evidence is yes. The `p4est_multirank` gate already
   pins the coarse/fine *closure*; this adds that the jump does not degrade the
   integral *rate* either.

   **One real exception, in L∞ at 4 ranks**, and it should not be glossed: gated
   `rho` L∞ is 0.712 against the control's 1.011, and gated `rho_v` L∞ is 0.525.
   So when the partition actually cuts the seam (np = 4 is the only one that
   does — see below), the *pointwise* order does degrade relative to a uniform
   forest, even though L1/L2 do not. That is consistent with `MusclSlopes`'
   documented degradation at a 2:1 interface being confined to the seam cells: a
   codimension-1 set is invisible to L1 and L2 and is exactly what L∞ reports.
2. **The exact-Dirichlet boundary treatment is the ceiling, and it is first
   order.** Whatever order the control reaches is the most this driver can
   measure, and the control reaches ≈1.

### Why the boundary is first order, and why the periodic ladder does not show it

The mechanism is already documented in the solver, and this benchmark's own band
rationale (above) states half of it: `muscl_flux_system` deliberately does not
reconstruct across a face carrying a `patch`, so every such face is first order.
On the **non-periodic** forest, every physical-boundary face carries a patch.

What changes between the two cases is not the size of the boundary error but
where it goes:

- **Periodic (the primary ladder).** Conservation makes the two sides of a
  patched face receive equal and opposite residual errors, so the `O(h)` error
  cancels and stays local, occupying a volume fraction `O(h)`. Hence `L1 ~ h²`
  survives, `L2 ~ h^1.5`, `L∞ ~ h¹` — exactly the `full` bands declared above,
  and what `ns-muscl2`'s interior rates of **1.70–2.08** confirm (23 of its 24
  interior checks pass; the one miss is `rho_u` L∞ at 1.697 against a 1.70
  floor). The `full`-domain norms on that path still miss their bands, so
  `ns-muscl2` is recorded overall as a **FAIL** — the cancellation argument
  bounds the seam error's *extent*, and the measured seam rates say the bound as
  declared was optimistic.
- **Dirichlet inflow (the forest).** There is no such cancellation. The inflow
  boundary injects an `O(h)` error that is then **convected across the whole
  domain** at `u₀ = 800 m/s`, so the `O(h)` error occupies an `O(1)` volume
  fraction and `L1` degrades to `h¹` globally.

This is the same effect Roy2004MMS reports as the dominant error source in his
own results, and avoiding it is precisely why the primary ladder here was made
exactly periodic (see "Three deliberate departures", above). The forest repeat
cannot be periodic — p4est's connectivity here is not — so it pays that cost,
and the control is what proves the cost is the boundary's and not the jump's.

**No band was added for the control.** Declaring one after seeing the gated path
fail would be band-shopping. It prints `DIAGNOSTIC`, always exits 0, and its
CSVs are committed separately under `results/control/`.

### Rank invariance splits by norm

Gated at `|p(np) − p(np=1)| ≤ 0.25`, the result is not uniform:

- **L1 and L2 are essentially rank-invariant.** Every np = 2 check passes (worst
  `rho_v` L1 at 0.245); np = 4 passes 4 of 8, the failures being near-misses
  (`rho_e` L1 0.258, `rho_v` L2 0.314, `rho_v` L1 0.346).
- **L∞ is not.** `rho` L∞ moves from 1.623 at np = 1 to 0.712 at np = 4
  (`|Δ| = 0.911`), and `rho_v` L∞ from 1.823 to 0.525 (`|Δ| = 1.298`). A
  pointwise maximum is the right statistic to notice this: it is dominated by
  whichever single cell is worst, and the partition changes which cells sit on a
  rank boundary.

The **error magnitudes** are not rank-invariant either, which the gated order
check alone would have hidden. At base N = 128, `L1(ρ)` is `2.03e-3` (np=1),
`3.33e-3` (np=2), `3.77e-3` (np=4) — 64% and 86% worse. The control shows
`+56%` at np = 4 on a mesh with **no coarse/fine faces at all**, so this is
reconstruction behaviour at *rank* boundaries, not a coarse/fine-interface
effect. The likely mechanism is that a one-deep halo supplies the cell means a
slope needs in an owned cell but not the slopes needed in a ghost cell, leaving
rank-boundary faces first order the same way patched faces are.

That mechanism is **independently confirmed from the other side** by the
concurrent `bench_verification` goal, which reached it by a different route (a
rank-invariance gate rather than an order ladder) and states it in
`validation/manifest.toml`:

> MUSCL is excluded from both halves and is NOT established to be
> rank-invariant: `MusclPlugin` is bounded to `CartesianMesh` (which
> `ForestMesh` does not implement), and FIELD's halo fills axis ghost slabs but
> not corner ghosts, so a slope AT a rank-boundary ghost cell has no transverse
> neighbour.
> — `verification_mpi_rank_invariance`, weakness

So the two gates agree, and they bracket the defect usefully: that gate records
that it had to *exclude* MUSCL under MPI because it is not known to be
rank-invariant, and this one *measures what the exclusion costs* — +64% / +86%
in L1 at np = 2 / 4, with the observed order itself holding in L1/L2 but not in
L∞. **That is a solver finding, filed as a follow-up, not something this gate
can fix.** It also means the forest rows here are the only MUSCL-under-MPI
order evidence in the repo, and they should be read with that caveat attached.

### Which rank counts actually test MPI across the jump

Reported by the driver so the rows cannot be over-read:

| np | cross-rank halo cells received | cross-rank coarse/fine faces |
|---|---|---|
| 1 | 0 | 0 |
| 2 | 1240 | **0** |
| 4 | 4345 | **992** |

p4est's partition at np = 2 splits the forest without cutting the 2:1 seam, so
**np = 2 exercises MPI but not MPI-across-the-jump**. Only np = 4 does both, and
it is also the weakest rank count — so the one configuration that tests the
hardest thing is the one that does worst. The driver's existing zero-halo guard
(`FAIL` if a multi-rank run exchanges no halo cells) keeps the np = 2 and np = 4
rows from being vacuous.

## What in here is reusable, and what is not (plugin harvest)

Reviewed after the benchmark was passing, per the harvest rule. Nothing is moved
in this PR — each item is a separate follow-up, so this PR stays a benchmark.

**Already generic, and already in a crate.** `cfd_solver::VolumetricSource` /
`SourcePlugin` / `source_system` is the minimal hook this gate needed, and it
was written as a crate addition rather than as example code because it is not
MMS-specific: it is `∂U/∂t + ∇·F(U) = S(x, t)` for *any* position/time-dependent
forcing — a body force, a prescribed volumetric heat release, a sponge layer.
It takes `(position, time)` and deliberately **not** the local state, because a
state-dependent source couples to the EOS and to the integrator's stage
structure and belongs in its own system.

**Candidates, filed as follow-ups:**

| what | where | who else wants it |
|---|---|---|
| grid-convergence/order machinery: `Acc` (volume-weighted L1/L2/L∞ with raw accumulators that reduce correctly across MPI ranks), `observed_orders` (Roy Eq. 14), `fitted_order`, `Bands`/`PathBand`/`Check`, `verdict` (monotonicity **+** band **+** asymptotic-range) | [`report.rs`](report.rs) | every ladder bench in the repo hand-rolls a fit, and **none of them applies an asymptotic-range check** — `isentropic_vortex_convergence`, `..._muscl_convergence`, `periodic_advected_pulse`, `poisson_mms`, `sod_exact_convergence`, `bench_stokes_first`, `bench_sedov_blast`, `bench_riemann_suite` |
| truncated-Fourier analytic field with exact derivatives to 2nd order **including the mixed one**: `Term`, `Primitive::{val,dx,dy,dxx,dyy,dxy,max_swing}` | [`mms.rs`](mms.rs) | `poisson_mms` rolls its own sinusoid; any future conduction / material-response / FEM / LBM MMS gate needs exactly this |
| position-dependent analytic Dirichlet BC that fills only `patch`-carrying faces, so cross-rank halo ghosts are left to the `Halo` phase | `MmsBc` + `mms_dirichlet_system` in [`forest_main.rs`](forest_main.rs) | every bench with an exact solution on a non-periodic domain. **It cannot go through `cfd_boundary::BoundaryCondition` today**: that trait's method is `ghost(interior, side, eos)`, with no position argument, so a position-dependent Dirichlet state is not expressible through it. That is the API gap to close, not just code to move. |
| MPI non-vacuity diagnostic: received halo cells and cross-rank coarse/fine faces per level, plus the guard that **fails** a multi-rank run exchanging zero halo cells | `topology_counts` in [`forest_main.rs`](forest_main.rs) | `p4est_multirank`, `bench_verification` (which measured "zero cross-rank C/F faces at np = 2" by hand), and every future `--features mpi_backend` gate. A multi-rank gate that can pass without exchanging anything is not a multi-rank gate. |
| Python side: independent re-derivation of observed order from a committed CSV, and the `gate.json` writer in the shape `tools/registry.py` consumes | [`sweep.py`](sweep.py) | the same ladder benches, plus every bench that now needs a `gate.json` to get a derived rather than transcribed `VALIDATION.md` row |

**Deliberately *not* promotable.** `Case::{euler,navier_stokes,source,
inviscid_flux,viscous_terms}` is compressible-Euler/NS-specific by construction
— it *is* the physics under test, and a generic MMS crate that bundled one set
of governing equations would be the wrong shape. The `Primitive` half above is
the part that generalises.

## Citation audit

This page makes about twenty specific claims about Roy2004MMS — section
numbers, equation numbers, two appendix tables, a figure, and five verbatim
quotations. None of them could be checked against the repo's reference
collection: `cfd_literature/` has the paper in `bibliography.md` and
`references.bib` marked only **"Verified: Crossref"**, which verifies that the
paper *exists*, and `nas_pdfs/` does not contain it. So every pointer on this
page was, until now, unverifiable from inside this repo.

The full text was therefore fetched and searched:

```bash
curl -L -o Roy_et_al_2004.pdf \
  http://ftp.demec.ufpr.br/CFD/bibliografia/erros_numericos/Roy_et_al_2004.pdf
uv run --quiet --with pypdf python -I -c "import pypdf; print('\n'.join(
  (p.extract_text() or '') for p in pypdf.PdfReader('Roy_et_al_2004.pdf').pages))"
```

22 pages, DOI 10.1002/fld.660, authors C. J. Roy, C. C. Nelson, T. M. Smith,
C. C. Ober — the paper this page cites. **The PDF is not committed** (it is
copyrighted, Wiley 2004); what is recorded here is the result of searching it.

| claim on this page | verdict against the full text |
|---|---|
| §3.2 is the MMS procedure, and lists **six** steps | **CONFIRMED** — §3.2 is titled "Method of manufactured solutions"; "The six steps required for implementing the method of manufactured solutions are: (Step 1) … (Step 6) …" |
| Eq. (A1), Appendix A: each primitive is a mean plus three terms | **CONFIRMED** — e.g. `ρ(x,y) = ρ₀ + ρ_x sin(a_ρx πx/L) + ρ_y cos(a_ρy πy/L) + ρ_xy cos(a_ρxy πxy/L²)`, and likewise for `u`, `v`, `p` |
| Table BI = supersonic Euler, Table BII = subsonic NS, Appendix B | **CONFIRMED**, both named in text and in Appendix B; shared constants `L = 1 m`, `γ = 1.4`, `R = 287.0`, and for NS `μ = 10 N s/m²`, `Pr = 1.0` |
| Eq. (9) = shear stress tensor, Eq. (10) = heat flux | **CONFIRMED** — Eq. (9) is `τ_xx = (2/3)μ(2∂u/∂x − ∂v/∂y)`, `τ_yy = (2/3)μ(2∂v/∂y − ∂u/∂x)`, `τ_xy = μ(∂u/∂y + ∂v/∂x)`, which is the Newtonian tensor with the `−(2/3)μ∇·u` trace correction; Eq. (10) is `q = −k∇T`. (Eq. (11), `k = γRμ/((γ−1)Pr)`, is the conductivity relation this benchmark also uses.) |
| Eq. (13) = error norms, Eq. (14) = observed order | **CONFIRMED** |
| Table I = five-level ladder at `r = 2` | **CONFIRMED** — "Table I. Meshes for the manufactured solutions": 129², 65², 33², 17², 9² at `h` = 1, 2, 4, 8, 16 |
| Fig. 8 plots observed order against `h` | **CONFIRMED** — "Figure 8. Observed order of accuracy of the density discretization error norms as the mesh is refined for the Euler case" |
| §4.1 Euler, §4.2 Navier–Stokes | **CONFIRMED** |
| "options that are not exercised by the given manufactured solution are not verified" | **CONFIRMED verbatim** (§3.2) |
| "solutions should be avoided which have negative densities, pressures, temperatures" | **CONFIRMED verbatim** (§3.2, with ", etc.") |
| "solutions should also be chosen that are sufficiently general so as to exercise all terms in the governing equations" | **CONFIRMED verbatim** (§3.2) |
| μ = 10 balances convection and diffusion, "the possibility of a 'false positive' on the order of accuracy test is minimized" | **CONFIRMED verbatim** (§4.2) |
| residual driven down ~13 orders of magnitude | **CONFIRMED** — "the steady-state residuals were reduced by at least 13 orders of magnitude from their initial levels" (the Premo code, double precision; the Wind code got 6, in single precision) |
| conclusions exclude variable transport properties and non-uniform meshes | **CONFIRMED** — the conclusions name "variable transport properties μ and k", and §4 states "since only uniform Cartesian meshes are examined, the codes cannot be said to be verified for arbitrary meshes" |
| *"the source terms were simply evaluated using the values at the control-volume centroid"*, §4.1 | **CONFIRMED verbatim (§4.1) — this row previously read "NOT IN THE PAPER — WITHDRAWN", and that was a FALSE NEGATIVE.** The sentence straddles a page break, so the `pypdf` extraction interleaves a copyright line, the p. 610 running head and the Figure 5 caption between "the source terms were" and "simply evaluated using the values at the control-volume centroid". A contiguous-string search therefore misses it. Both halves are present, adjacent and within §4.1. Roy's sentence also opens *"For a given control volume"*, so the claim in the old withdrawal note that his codes are node-centred and the question "does not arise" is wrong too. Citation restored here and in `cfd_solver`. |
| "the manufactured solution *need not be physical*", attributed to Roy | **NOT HIS WORDING — WITHDRAWN.** His §3.2 says the form "is somewhat arbitrary, it should be chosen to be smooth, infinitely differentiable and realizable". The gloss is a fair description of MMS in general but is no longer presented as a quotation or as his guidance. |

**How to search this PDF, because the first audit got it wrong.** A literal
search of the `pypdf` output is unreliable and produced one false accusation of
fabrication (the row above). Two extraction artefacts cause it:

1. **Page furniture interleaves.** Any sentence crossing a page break has a
   copyright line, a running head and sometimes a figure caption spliced into
   the middle of it.
2. **Ligatures become glyph names.** `infinitely` extracts as `in/FFnitely`,
   `differentiable` as `di/VTerentiable`, `sufficiently` as `su/SOciently`,
   `verified` as `veri/FFed`. Every quotation containing *ff*, *fi* or *ffi*
   fails a literal search while being verbatim correct.

So search normalized fragments, not whole sentences:

```bash
python3 -I -c '
import re,sys
t=open(sys.argv[1]).read()
norm=lambda s: re.sub(r"[^a-z0-9]","",s.lower())
print("FOUND" if norm(sys.argv[2]) in norm(t) else "MISS")' roy.txt "exercise all terms"
```

**Audit status after the re-check: one of roughly twenty citations is wrong, not
two.** The survivor is the *"need not be physical"* gloss, which is genuinely
not Roy's wording and stays withdrawn — his §3.2 asks for a *realizable*
solution, which is close to the opposite. The centroid citation was correct all
along and is restored. Every other verdict in the table was re-confirmed by
normalized-fragment search against a freshly fetched copy of the PDF
(`curl` command above; 22 pages, 46 942 extracted characters).

## Weaknesses — what this does **not** verify

Stated plainly, because a verification gate that oversells itself is worse than
none.

1. **Order on smooth solutions says nothing about shock-capturing accuracy.**
   This is the central limitation. Both manufactured solutions are infinitely
   differentiable by construction, which is what makes a formal order
   measurable at all. Across a shock every scheme here collapses to first order
   locally regardless of its formal order, limiters activate, and the TVD
   machinery that is dormant on this case becomes the dominant source of error.
   A ≈2 here is **no evidence** about Sod, a blast wave, a detached bow shock, or
   the plume/re-entry cases this tier is being built toward. `sod_shock_tube`
   and `sod_exact_convergence` are the gates for that, and they are the reason
   the MUSCL default limiter is minmod while this case must select
   monotonized-central to see 2nd order at all.

2. **Terms bypassed by the manufactured solution, and therefore unverified.**
   Roy: *"options that are not exercised by the given manufactured solution are
   not verified."*
   - **The whole `z` direction.** `w ≡ 0` and `∂/∂z ≡ 0`, so the z-momentum
     equation, the `∂/∂z` flux derivatives, and every 3-D cross term
     (`∂(ρuw)/∂x`, `∂(ρvw)/∂y`, …) carry no error. This is a **2-D**
     verification embedded in a 3-D code, exactly as Roy's is.
   - **Nothing cross-validates the assumed viscous operator against the
     solver's.** The source is now derived against the full Newtonian stress
     tensor, which is what `cfd_solver::viscous_face_flux` implements, and the
     NS orders are measured against it — but the agreement between the two is
     asserted by reading the code, not by a test. An earlier revision of this
     section had the operator exactly backwards (it claimed the solver
     implemented only `μ∇²u` and that the omitted stress terms were a
     *modelling* gap in `dev_field_efvm`); the solver in fact implements Roy's
     Eqs. (9)–(10) in full, and the section above now quotes the four lines of
     `viscous_face_flux` that show it, including why the dissipation function
     `τ:∇u` is present as a consequence of the flux being conservative. That
     is a code reading, not a measurement. Until the cross-validation lands,
     treat the match as unverified. The sibling goal
     `auto/cfd-efvm-mms-viscous-operator-crossvalidation` is the gate that
     measures the shipped operator against the continuum; it is not on `main`
     yet and **no number on this page depends on it**.
   - **Variable transport properties.** `Viscosity::Constant` is pinned, so the
     Sutherland `μ(T)` path and the `T`-dependence of `κ` are not exercised
     (Roy lists the same exclusion in his conclusions).
   - **Shock-capturing limiters at a genuine extremum-clipping event**, the
     Rusanov flux, the structured fast path (`flux_fast_system`), the immersed
     boundary, and all boundary conditions other than FIELD's periodic wrap and
     the analytic Dirichlet fill.
   - **Non-uniform and curvilinear meshes.** Only uniform Cartesian cells and
     p4est's isotropic 2:1 refinement. Roy excludes the same.

3. **The bands are not 2.0 in every norm**, for the two documented first-order
   implementation features above. The L∞ order on the full domain is expected to
   be ≈1 for the MUSCL paths. That is a real accuracy limit of the current
   solver, visible here for the first time, and the `interior` bands are what
   isolate the interior scheme from it.

4. **Not iterative convergence to machine zero — and on the inviscid path this
   is now known to corrupt the measured order.** Roy drives the steady-state
   residual down 13 orders of magnitude; this gate marches a fixed end time
   instead, for the cost reason explained above, so the measured error is a
   mixture of the steady discretization error and an unrelaxed transient.

   An earlier version of this section asserted that both parts scale as `h^p`
   and therefore *"the order is unaffected"*. **The first run of this benchmark
   disproved that**, and the claim is withdrawn. The evidence is the
   `residual_ratio` column of the emitted CSVs — the end-of-run residual norm
   divided by the initial one, which is the truncation error of the manufactured
   problem:

   | N | `euler-hllc1` resid/resid₀ | `ns-hllc1` resid/resid₀ |
   |---|---|---|
   | 16 | 0.294 | 0.602 |
   | 32 | 0.560 | 0.660 |
   | 64 | 0.855 | 0.696 |
   | 128 | 1.210 | 0.715 |
   | 256 | 1.559 | 0.725 |

   For `ns-hllc1` the ratio converges to a constant (~0.72): every level sits at
   the *same* point in its relaxation, the transient contributes the same
   multiple of `h^p` on every mesh, and the observed order is clean (0.988, with
   |Δp| = 0.011). For `euler-hllc1` the ratio **grows without bound under
   refinement**: the only damping on the periodic inviscid path is the scheme's
   own `O(h)` numerical dissipation, so as `h → 0` the transient is damped *less*
   and each finer mesh is relaxed *less* than the one before it. The error being
   differenced across the ladder is then not a fixed multiple of `h^p`, the
   ladder never enters its asymptotic range, and the observed order comes out at
   ≈0.79 and still climbing rather than at 1.

   So this is a **defect in the benchmark's time-marching design, not (on this
   evidence) a defect in the solver**: nothing here shows the first-order
   inviscid discretization is not first-order, only that this measurement cannot
   establish that it is. The `euler-hllc1` FAIL is recorded as a FAIL rather
   than explained away, and fixing it — by driving the residual to steady state,
   or by measuring the order of the initial truncation-error norm directly,
   which needs no relaxation at all — is filed as a follow-up. The viscous paths
   are unaffected: physical viscosity supplies `h`-independent damping, which is
   exactly why `ns-hllc1` and `ns-muscl2` behave.

   The error *constants* are in any case not Roy's and should not be compared to
   his figures.

5. **The forest repeat establishes less than it was designed to, and the limit
   is the boundary, not the mesh.** Because the exact-Dirichlet treatment caps
   the measurable order at ≈1 (shown by the control, above), the forest ladder
   **cannot** confirm or deny that the 2:1 jump preserves *second* order. What it
   does establish is narrower and should be quoted that way: the jump does not
   degrade the observed L1/L2 order *below the ≈1 ceiling the boundary already
   imposes*, and it does degrade L∞ at 4 ranks. Proving the jump preserves 2nd
   order needs a periodic forest or a higher-order boundary closure, and is filed
   as a follow-up. Until then, "order survives the refinement jump" is supported
   only in the integral norms and only against a first-order reference.

6. **`np = 2` does not test MPI across the refinement jump at all**
   (cross-rank coarse/fine faces = 0), and `np = 1` tests no MPI. Only `np = 4`
   exercises both, so the MPI-across-a-jump claim rests on a single rank count.

7. **The observed order is not rank-invariant in L∞**, and the error magnitudes
   are not rank-invariant in any norm (+64% / +86% in L1 at np = 2 / 4). The
   control reproduces this on a mesh with no coarse/fine faces, so it is a
   rank-boundary reconstruction effect in the solver, filed as a follow-up. A
   reader should not take "the order survives decomposition" as implying the
   *solution* is partition-independent here: it is not, and `bench_verification`
   checks rank invariance of the state separately.

8. **The source-term quadrature caps the measurable order at 2.** The midpoint
   rule at the cell centroid is itself `O(h²)`, so this harness cannot measure
   an order above 2 and cannot distinguish a 2.0 scheme from a better one. Fine
   for the schemes gated here; a blocker for any future higher-order path.

9. **One ladder, one set of constants, one domain.** Roy's own caution applies:
   verification evidence is for "the options exercised", on the meshes used.

10. **AI-assisted implementation.** The solution form, source derivation,
   harness, and this document were produced with AI assistance. The available
   checks are the independent finite-difference verification of the source term,
   the independent recomputation of every order in `sweep.py` from the CSVs, the
   pre-declared bands, and review — not a claim of broad solver verification.

   The concrete realisation of this risk, on this page, is the **Citation
   audit** above: of roughly twenty citations to Roy2004MMS, two were wrong, and
   one of those was a **fabricated quotation** that had been written into a
   `cfd_solver` doc comment with a section number attached. It survived because
   the repo's reference collection records this paper as "Verified: Crossref" —
   existence only — and does not hold its text, so nothing in the normal
   workflow could have caught it. Both are now withdrawn in place rather than
   quietly deleted. Treat any *remaining* un-audited citation in this repo as
   carrying the same risk until someone does to it what the audit section does
   to these: fetch the source and search it.

11. **The committed CSVs are not bit-reproducible across architectures, and
   `cmp` is the wrong tool for checking them off-host.** The four uniform-mesh
   ladders were produced on `arm64` (the Mac minis); re-run on `x86_64` they
   differ in their last bits — worst relative difference 3.6e-14
   (`euler-hllc1`) and 1.6e-10 (`euler-muscl2`) over 120 rows each, with
   `steps`, `n_cells` and `t_final` agreeing exactly. That is differing `libm`
   and differing FMA contraction, not a disagreement: recomputed from the
   `x86_64` files, every gated observed order moves by at most **2.4e-10**
   against bands no narrower than 0.55, and every verdict is identical. The
   three forest ladders *are* bitwise reproducible, because they were produced
   on `x86_64` in the first place — which is the control that pins the cause on
   architecture. Anyone reproducing this gate off-host should compare observed
   orders and verdicts, which is what `sweep.py --no-run` does, rather than
   running `cmp`. Earlier bit-identity claims in
   [`results/reproduction/README.md`](results/reproduction/README.md) are all
   *within*-architecture and are labelled as such.

12. **The citation audit is a text search, not a reading.** It confirms that the
   quoted strings, section numbers, equation numbers and table contents are what
   this page says they are. It does **not** establish that this benchmark's
   *interpretation* of Roy's method is faithful, that the constants here are
   comparable to his, or that his results are correct. The error constants are
   explicitly not his (weakness 4), and the comparison to his figures is not made.
