# Low-Mach-number behaviour of the collocated Godunov scheme

**Status:** VALIDATION — **case 1 run and gated: A1/A2/A3 all PASS**
(`q = 2.0169` against a `q = 2` band declared before the run), **with a
quantified limit on what that PASS establishes** — see weakness 10 and
[_That prediction was not borne out_](#that-prediction-was-not-borne-out-and-this-is-what-happened-instead).
Case 2 declared and **WITHHELD**
(see [below](#case-2--the-gresho-rotating-vortex-at-low-mach-withheld)).
The committed records are **run 11**: a complete 15-shard sweep on a base whose
`crates/` delta **rewrites 41 lines of `crates/cfd_boundary`** — see
[_The eleventh base change_](#the-eleventh-base-change-edits-cfd_boundary-and-the-eleventh-sweep-landed-on-one-mini). Run 11 landed
**all 15 shards on mini-2**, because mini-1 had no free slot; the two-Mac
fan-out the goal asks for is run 10, on the previous base, which split 9/6 and
is bit-identical — see [_On hosts_](#on-hosts--this-paragraph-lives-outside-the-generated-block-on-purpose).
**Evidence tier:** **analytical** — the asymptotic expansion of the Euler
equations in the reference Mach number, with bands declared before any run

Nothing in this repository measured low-Mach behaviour before this benchmark.
Every long-run target with a subsonic region depends on it: the subsonic core
of a re-entry wake, the plenum of a plume, and any future conjugate-heat-transfer
case. This benchmark measures what the solver actually does there, and reports
the answer whatever it is.

### What is in scope here, and what is not

This directory declares **two** cases. Only the first was run.

| case | what it measures | state |
|---|---|---|
| **1 — asymptotic** (`asymptotic.toml`) | the exponent `q` in `Δp/p̄ ∝ M^q` on a fixed grid over five Mach numbers, against Guillard & Viozat's expansion | **run, gated, reported below** |
| **2 — Gresho** (`gresho.toml`) | kinetic-energy and peak-speed retention of the Gresho rotating vortex over a four-level grid ladder, against Miczek et al. Table 1 | **WITHHELD — not run** |

Case 2 is the deliberately larger half: its ladder reaches `N = 256` at
`M = 0.1` and its cross-code sweep reaches `M = 10⁻³`, where explicit stepping
costs ~1000× the `M = 10⁻¹` run. Splitting it off is what made case 1 fit in a
budget at all. Its code, its initial-condition unit tests and its bands are all
committed here and verified by `cargo test`; what is missing is the sweep. It is
named as the follow-on rung and belongs to a separate goal — `sweep.py` in this
directory will not gate or plot it, so an un-run case cannot acquire a verdict.

### Why there is no boundary condition anywhere in this measurement

Both cases are **fully periodic in x and y** — slip walls appear only on the
inert z axis of the single-cell-thick slab, where `w ≡ 0`, so they never act. No
boundary condition takes part in either measurement, which is deliberate: it
keeps the result free of boundary-treatment error, and it keeps this benchmark
from overlapping the concurrent `bench_subsonic_inflow` work.

Run it:

```
examples/bench_low_mach/sweep.py                    # case 1, sharded over the two Macs
examples/bench_low_mach/sweep.py --local            # ... or locally
examples/bench_low_mach/sweep.py --max-secs 900     # ... with a hard per-run cap
examples/bench_low_mach/sweep.py --merge-only       # re-gate + re-plot the committed records
```

`sweep.py` needs `matplotlib`; on elizabeth-hpc that is `~/.venvs/bench/bin/python`.

Three committed artefacts let a reader check this benchmark without a Mac, a
cluster or `matplotlib`:

```
examples/bench_low_mach/results/*.jsonl    # one record per run, as it finished
examples/bench_low_mach/results/gate.log   # every gated number beside its band
examples/bench_low_mach/rerun_compare.py   # two record sets, field by field
examples/bench_low_mach/x86_compare.py     # aarch64 vs x86_64, per-target gates
examples/bench_low_mach/row_check.py       # the VALIDATION.md row vs bench.toml
```

`row_check.py` exists because the whole-tree index generator cannot run on this
base — three *other* benchmarks' fragments are broken on pristine `origin/main`,
listed [below](#the-ninth-base-change-adds-a-flux-scheme-and-the-ninth-sweep-completed-on-both-minis)
— so this row is maintained by hand and the hand-maintained text is checked
against what the fragment renders, rather than being asserted to match.

`results/gate.log` is written by `sweep.py` on every gate, carries no wall clock,
host or path, and is what `examples/bench_low_mach/bench.toml` reads so that the
row in [`examples/VALIDATION.md`](../VALIDATION.md) quotes this gate's own output
instead of a number retyped by hand. `q` and `s` are log-log fits *across* the
five gated records, so they are in no single record's JSON and the index
generator cannot derive them — hence a log.

or case 1 on its own, which gates itself:

```
cargo run --release -p dev_field_efvm --bin bench_low_mach -- \
    examples/bench_low_mach/asymptotic.toml
```

**The wall-clock cap.** `--max-secs <S>` bounds each individual run. Explicit
stepping sets `dt` by `|u| + a` with `a = U₀/M`, so at fixed physical time the
step count grows as `1/M` and the two lowest Mach numbers hold essentially the
whole sweep's cost. A run that hits the cap is written out with
`"truncated": true` — so its cost is on the record — and is then **excluded from
every fit** by both the binary and `sweep.py`, which refuse to proceed and
report it as WITHHELD. A truncated run reached a different physical time from
its neighbours; fitting an exponent through it would compare different problems,
which is worse than having no number. Each record is appended and flushed as its
run finishes, so a shard killed in its last and most expensive run still leaves
every cheaper run on disk.

---

## Case 1 — the low-Mach asymptotic scaling test

### Reference, by equation number

**H. Guillard and C. Viozat, "On the Behavior of Upwind Schemes in the Low Mach
Number Limit", INRIA Research Report RR-3160 (April 1997)**; journal version
*Computers & Fluids* **28**(1):63–86 (1999), DOI
[10.1016/S0045-7930(98)00017-6](https://doi.org/10.1016/S0045-7930(98)00017-6).
Read in full as RR-3160 (HAL `inria-00073529`); equation numbers below are
those printed in the report.

Non-dimensionalise the compressible Euler equations with a reference Mach
number `M* = u*/a*` (RR-3160 eq. 7) to get the system eq. (8) with the state law
eq. (9), then expand every variable in powers of `M*`. Collecting terms:

| order | result | equation |
|---|---|---|
| `1/M*²` | `∇p₀ = 0` | (10) |
| `1/M*` | `∇p₁ = 0` | (11) |
| `0` | the order-0 Euler system | (12.a–c) |

RR-3160 p. 5 draws the conclusion directly:

> *"The order `1/M*²` and `1/M*` equations imply that the pressure is constant
> in space up to fluctuations of order `M*²`. Thus we may write:
> `p(x,t) = P₀(t) + M*² p₂(x,t)`."*

and the order-0 system reduces to the incompressible Euler equations, eq. (13).

The *discrete* system does not inherit that scaling. RR-3160 **Proposition 3.1**:

> *"The solutions of the discrete Euler equations (14) support pressure
> fluctuations of order `M*`:*
> &nbsp;&nbsp;&nbsp;&nbsp;`p(x,t) = P₀(t) + M* p₁(x,t)`&nbsp;&nbsp;&nbsp;&nbsp;**(24)**"

and p. 12 states the consequence we measure:

> *"Therefore, on a fixed mesh (δ = constant), we cannot recover the correct
> scaling of the pressure with the Mach number. … Moreover the ratio between the
> numerical pressure fluctuations and the exact ones will increase as the Mach
> number goes to zero."*

RR-3160 Fig. 2 shows this on a fixed 3114-node NACA0012 mesh. From the printed
pressure extremes — `71.0919 / 73.5268` at `M∞ = 0.1`, `7138.77 / 7159.34` at
`10⁻²`, `714244 / 714446` at `10⁻³` — the normalised fluctuation
`(p_max − p_min)/p_min` is `3.42e-2`, `2.88e-3`, `2.83e-4`, a fitted exponent of
**1.04**, i.e. `O(M)` and not `O(M²)`. Those three points are plotted alongside
ours. RR-3160 Fig. 3 plots exactly the quantity this case measures,
`(p_max − p_min)/p_max` against the inflow Mach number, and p. 14 reads: *"In
perfect agreement with the theoretical predictions, it is easily checked that
the pressure fluctuations are proportional to the Mach number. Thus the accuracy
of the numerical results in the incompressible limit is very low and this
accuracy deteriorates as the Mach number decreases."*

**And the report predicts this specifically for a second-order scheme like
ours.** RR-3160 p. 14, immediately after Fig. 3:

> *"One way to recover a better accuracy could be to use an improved spatial
> approximation. On figure 3 is also plotted the results obtained with a second
> order MUSCL type scheme. Although, the previous theory does not strictly apply
> to this case where the dissipative terms are of fourth order while the theory
> has been performed for second order dissipative terms, it can be seen that the
> pressure fluctuations still scale approximately with the Mach number and not
> with its square. Therefore the use of second order schemes gives only a
> marginal improvement with respect to the first order ones."*

So the expected outcome for the HLLC + MUSCL scheme gated here is `q ≈ 1`, i.e.
a **FAIL of A1**. The band is still set at the *correct* scaling `q = 2`, not at
the expected one: a gate records what a correct solver must do, and a benchmark
whose band is fitted to the known defect measures nothing. The remedy the report
identifies is the **preconditioned dissipation** of its §4 — replacing Roe's
`|A|Δq` by `P⁻¹|PA|Δq`, eq. (25) — which its Fig. 6 shows recovers `q = 2`
exactly.

> ### That prediction was not borne out, and this is what happened instead
>
> The paragraph above was written and committed **before** the sweep ran, and it
> is left standing because a prediction is only worth anything if it is still
> legible after the measurement. The measured exponent is
> **`q = 2.0169`, inside the `q = 2` band — A1 PASSES**, at all three
> resolutions (`q = 1.97 / 2.02 / 2.00` at `N = 32 / 64 / 128`). A2 passes too,
> with `s = +0.011`: the velocity error is **flat** in Mach number, not growing
> as `1/M`. The numbers are in [_Measured result_](#measured-result) below.
>
> **This is not evidence that the solver is low-Mach consistent, and the
> benchmark says so with a number.** The reason is structural, and it is a
> property of *this test*, not of the solver: the initial condition is
> deliberately well prepared, so `Δp/p̄ = γM²` is already correct at `t = 0`, and
> the vortex is a steady solution, so it stays correct. Any spurious `O(M)`
> component is measured on top of that `O(M²)` pedestal and is invisible until it
> exceeds it. Working that through (see
> [_What A1 is and is not sensitive to_](#what-a1-is-and-is-not-sensitive-to-reported-not-gated))
> bounds a spurious `C·M` mode at **`|C| ≲ 4.2e-4`** and puts the Mach number at
> which such a mode would finally dominate the pedestal at **`M ≈ 3e-4`** —
> about 10× below the lowest point run here, at ~10× the cost per point.
> Supporting evidence that there is no systematic `O(M)` mode at this level: the
> excess over the pedestal **changes sign** across the gated row, so it behaves
> like truncation error on a smooth, well-resolved flow rather than a one-signed
> mode.
>
> **Why the disagreement with RR-3160 Fig. 3 is not a contradiction.** Their
> measurement is a *steady external* flow around a NACA0012 on an *unstructured*
> mesh, iterated to steady state, with a stagnation point and a far-field
> boundary. Ours is a smooth, fully periodic, *unsteady-but-steady-state-exact*
> cellular vortex on a *uniform Cartesian* grid, run for 0.159 of a rotation,
> with no boundary and no stagnation point. Those differ in mesh family,
> boundary treatment, flow topology and integration length, and this benchmark
> measured only one of them. It would be easy, and wrong, to write here that the
> difference "is" the mesh family: the low-Mach behaviour of upwind schemes is
> reported in the literature to depend on cell geometry, but **we did not read a
> primary source for that claim in preparing this benchmark and do not cite one**,
> and we did not run the controlled comparison that would settle it. It is
> therefore recorded as an open question with a proposed follow-on, not as an
> explanation.
>
> The preconditioning remedy of RR-3160 §4 remains the right follow-up, but the
> honest justification for it has changed: it is no longer "our solver shows the
> `O(M)` mode and preconditioning would fix it", it is "this configuration cannot
> resolve whether our solver has the `O(M)` mode, and the configurations where
> the mode is documented to appear are the ones to run next".

**Provenance of this section.** The RR-3160 quotations and equation numbers above
were transcribed on the branch this work continues from
(`auto/cfd-efvm-low-mach-accuracy-gresho`), whose author states the report was
read in full as HAL `inria-00073529`. They were **not independently re-read while
making the measurement reported below**, so they carry that branch's authority,
not a second reading's. The quantities actually gated here do not depend on the
quotations being verbatim — `q = 2` for the continuous limit is standard
low-Mach asymptotics — but the specific equation numbers and the Fig. 2 pressure
extremes do.

### Setup

A 2D Taylor–Green cellular vortex on `[0, 2π]²`, fully periodic:

```
u = U₀ sin(kx) cos(ky),   v = −U₀ cos(kx) sin(ky),   k = 2π/L = 1,   U₀ = 1
ρ = ρ₀ = 1
p = p∞ + (ρ₀U₀²/4)(cos 2kx + cos 2ky),   p∞ = ρ₀U₀²/(γM²)
```

This velocity field is an **exact steady solution of the 2D incompressible Euler
equations**: its vorticity `ω = 2U₀k sin(kx) sin(ky)` is a function of the
streamfunction `ψ = (U₀/k) sin(kx) sin(ky)` (namely `ω = 2k²ψ`), so the nonlinear
term is a pure gradient and the flow does not evolve. `p∞ = ρ₀U₀²/(γM²)` makes
the reference Mach number exactly `M = U₀/a∞`, and makes the *initial* pressure
fluctuation `Δp/p∞ = γM²` — the initial condition is "well prepared" in the
sense of eq. (10)–(12), so any `O(M)` component at `t_final` was manufactured by
the scheme. The pressure–velocity balance and the divergence-free condition are
verified by finite differences in the binary's own unit tests, not assumed.

Scheme: HLLC + MUSCL with the monotonized-central limiter + TVD-RK3, CFL 0.4,
`t_final = 1.0` **the same at every Mach number** (that is what makes this an
asymptotic test rather than five unrelated problems). `t_final = 1.0` is
`1/(2π) ≈ 0.159` of the vortex-core rotation period `T_rot = 2π`.

Sweep: `M ∈ {0.3, 0.1, 0.03, 0.01, 0.003}`. The gate is evaluated at the fixed
grid `N = 64`; `N = 32` and `N = 128` are run as well, not gated, to show
whether the measured exponents are a property of the scheme or of `N = 64`.

### Bands, declared before the run (`asymptotic.toml`)

| id | quantity | band | why |
|---|---|---|---|
| **A1** | exponent `q` in `Δp/p̄ ∝ M^q` | `1.8 ≤ q ≤ 2.2` | `q = 2` is RR-3160 eq. (10)–(12); `±0.2` is the fitted-order tolerance this repo already uses (`isentropic_vortex`) |
| | | `q ≤ 1.5` ⇒ report **confirmed** Godunov `O(M)` mode | halfway between the predicted failure `q = 1` (eq. 24) and the correct `q = 2` |
| **A2** | exponent `s` in `‖u − u_inc‖₂ ∝ M^s` | `s ≥ −0.2` | `s = 0` is bounded; `s = −1` is exactly the `1/M` growth of RR-3160 p. 12 |
| | | `s ≤ −0.5` ⇒ report **confirmed** inverse-Mach growth | |
| **A3** | worst relative `L2` velocity error | `≤ 0.5` | guards the degenerate pass: a scheme that annihilates the vortex has small pressure fluctuations and a flat error curve |

---

## Case 2 — the Gresho rotating vortex at low Mach (WITHHELD)

> **WITHHELD: this case was not run.** Everything below — the initial condition,
> its equation-numbered provenance, the cross-code reference and the four bands
> G1–G4 — is **declared** and is committed in `gresho.toml`, and the initial
> condition is verified against its governing equation by `cargo test`. No
> number in this section is a measurement of this solver, and no verdict is
> claimed for G1–G4. This is the **follow-on rung**, to be run by a separate
> goal, for the reason given in [_What is in scope here_](#what-is-in-scope-here-and-what-is-not):
> the four-level ladder to `N = 256` plus a Mach sweep to `10⁻³` costs far more
> than case 1, and running it here would have cost case 1 as well — which is
> exactly how the combined goal failed the first time, with both halves
> unmeasured. The follow-on should run the **four-level ladder `N ∈ {32, 64,
> 128, 256}` at `M_max = 0.1`** and the cross-code row at `N = 40`, and should
> re-enable the Gresho path in `sweep.py` (deleted here, not hidden: see the
> module docstring).

### Reference, and an honest note about it

The vortex is **P. M. Gresho and S. T. Chan, Int. J. Numer. Methods Fluids
**11**(5):621–659 (1990)**, DOI
[10.1002/fld.1650110510](https://doi.org/10.1002/fld.1650110510).

**We could not read that paper.** Wiley returns HTTP 403; OpenAlex reports
`oa_status: closed` with no repository copy; there is no OSTI/UCRL preprint. We
say so rather than cite an equation number we did not see. Instead we take the
initial condition, by equation number, from the earliest openly readable
restatement we could actually read:

> **F. Miczek, F. K. Röpke and P. V. F. Edelmann, "New numerical solver for
> flows at various Mach numbers", *Astronomy & Astrophysics* **576**, A50
> (2015)**, DOI
> [10.1051/0004-6361/201425059](https://doi.org/10.1051/0004-6361/201425059),
> §4 "Testbed: the Gresho vortex problem" — which credits Gresho & Chan (1990)
> for the vortex and Liska & Wendroff (2003) for its first application to the
> compressible Euler equations.

and then **we verify it ourselves** rather than trusting the transcription: the
binary's unit tests differentiate the pressure profile and check
`dp/dr = ρ u_φ²/r` on every branch, check continuity at both branch joins, and
check that `M_max` really is attained at `r = 0.2`. If the formulae below were
mis-transcribed, `cargo test` fails rather than every number in this benchmark
quietly shifting.

On `[0,1]²` with periodic boundaries, `ϱ = ϱ₀ = 1`, vortex at `(0.5, 0.5)`,
`r = √((x−0.5)² + (y−0.5)²)`:

```
           ⎧ 5r,       0   ≤ r < 0.2
u_φ(r)  =  ⎨ 2 − 5r,   0.2 ≤ r < 0.4          (Miczek et al. §4, unnumbered)
           ⎩ 0,        0.4 ≤ r

           ⎧ p₀ + (25/2) r²,                                0   ≤ r < 0.2
p(r)    =  ⎨ p₀ + (25/2) r² + 4(1 − 5r − ln 0.2 + ln r),    0.2 ≤ r < 0.4   (13)
           ⎩ p₀ − 2 + 4 ln 2,                               0.4 ≤ r

M(r)    =  u_φ(r) / √(γ p(r)/ϱ₀)              (Miczek et al. §4, unnumbered)
p₀      =  ϱ₀ u²_φ,max / (γ M²_max) − 1/2     (14)
```

`u_φ,max = 1` at `r = 0.2`. The core `r < 0.2` is in solid-body rotation at
`Ω = u_φ/r = 5`, so **one revolution is `T = 2π/5 = 1.2566370614…`** — the same
physical duration as Miczek et al.'s `t = 1.0`, since they set `qᵣ = 0.4π xᵣ/tᵣ`.

`γ = 1.4`. Miczek et al. do not state `γ` for this test; it enters the setup only
through eq. (14) for `p₀` and through the Mach definition, so the low-Mach
dynamics are insensitive to it. The choice is recorded rather than hidden.

### Cross-code reference

**Miczek et al. (2015) Table 1** — "Percentage of kinetic energy compared to the
initial value after one revolution (t = 1.0) of the Gresho vortex", 40×40 cells,
unlimited piecewise-linear MUSCL reconstruction, implicit ESDIRK34, advective
CFL 0.5:

| initial max. Mach | 10⁻¹ | 10⁻² | 10⁻³ |
|---|---|---|---|
| **not preconditioned** (Roe flux) | 94.47 | 74.52 | 49.24 |
| preconditioned | 98.70 | 98.72 | 98.72 |
| preconditioned (explicit RK3) | 97.70 | 97.74 | 98.31 |

The "not preconditioned" row is the one comparable to this solver: a standard
Godunov-type flux with no low-Mach correction.

### Setup

Four-level grid ladder `N ∈ {32, 64, 128, 256}` at `M_max = 0.1`, one revolution;
plus the reference's own grid `N = 40` swept over the reference's own Mach
numbers `M_max ∈ {0.1, 0.01, 0.001}`. Same scheme as case 1 (HLLC + MUSCL/MC +
RK3, CFL 0.4).

### Bands, declared before the run (`gresho.toml`) — declared, not evaluated

| id | quantity | band | why |
|---|---|---|---|
| **G1** | `E_kin(T)/E_kin(0)` across the ladder | strictly increasing in `N` | the vortex is steady; refining must reduce the numerical dissipation |
| **G2** | peak-speed retention across the ladder | strictly increasing in `N` | same, for the peak angular velocity the goal names |
| **G3** | `E_kin(T)/E_kin(0)` at every `(N, M)` | `≤ 1 + 1e-9` | a scheme may dissipate a steady vortex but must never gain energy; Miczek et al. Fig. 3 shows central fluxes doing exactly that |
| **G4** | retention at `N = 40`, `M = 0.1` | `0.78 … 1.00` | the reference loses 5.53 % over one revolution; we allow up to **four times** that loss. The factor of four is a declared judgement about the two schemes' differences — limited (MC) MUSCL + HLLC + explicit TVD-RK3 here, unlimited MUSCL + Roe + implicit ESDIRK34 there — fixed before the sweep, not fitted to the result |

The Mach dependence of the cross-code retention is **reported, not gated**: a gate
that demanded we reproduce the reference's degradation would penalise the solver
for being better than the reference, which would be the wrong incentive.

---

## Where this benchmark is weak

State these before reading the numbers. Items 1–4, 6–9 and 12 bear on the case-1
result reported below; item 5 is about what is missing, and items 10–11 are the
two that most limit what the PASS below may be cited for. The list is
deliberately not in order of importance: **read 10 and 11 first.**

1. **There is no exact compressible solution.** The Taylor–Green vortex is an
   exact *steady* solution of the **incompressible** Euler equations. Run
   compressibly it is only approximately steady, with the departure itself
   `O(M²)`. Every number here is therefore "deviation from the incompressible
   limit", not "error against an exact compressible solution". At `M = 0.3` that
   `O(M²)` physical departure is ≈ 10 % of the signal and is **not** separated
   out; at `M ≤ 0.03` it is negligible against what we measure. Because the
   contaminated point is the *largest* Mach number, it is also the one with the
   most leverage on a log–log fit over five decades — see item 8.
2. **Time-step collapse at the lowest Mach numbers limits the achievable
   physical time.** The explicit CFL condition is set by `|u| + a` with
   `a = U₀/M`, so at fixed physical time the step count grows as `1/M`.
   `t_final = 1.0` is deliberately short — `0.159` of a vortex-core rotation —
   which is why this is a scaling test rather than a long-time integration. A
   defect that only appears after many rotations would not be caught here.
3. **Explicit time stepping means the cost grows as the inverse Mach number.**
   The `M = 0.003` run takes ~100× the steps of the `M = 0.3` run for the same
   physical time. This is a property of the method, not of the benchmark, and it
   is the same economics that motivates a preconditioned or implicit low-Mach
   path. It also bounds how far down in Mach this benchmark can usefully go, and
   it is why `--max-secs` exists.
4. **Serial, uniform, structured, 2D.** Nothing here exercises AMR, MPI-rank
   periodic exchange, p4est forests, viscous terms, or three-dimensional flow.
5. **The cross-code half of the planned benchmark is missing.** Case 1 is an
   *analytical* test: it checks the solver against an asymptotic expansion, not
   against another code's numbers. The cross-code comparison that would have
   put a second, independent kind of evidence under the same conclusion is case
   2, and case 2 was not run. Until the follow-on runs, nothing here is
   cross-code evidence.
6. **A single limiter and flux.** `minmod`/`rusanov` are selectable in the
   config but are not swept; the measured exponents are for the HLLC + MC
   combination. Guillard & Viozat's analysis is carried out for second-order
   dissipative terms and they note (p. 14) that it "does not strictly apply" to
   a MUSCL scheme, whose dissipation is fourth order — they observe the `O(M)`
   scaling survives anyway, but our agreement with them is therefore an
   empirical agreement, not an instance of a theorem.
7. **One exponent, five points, one grid.** `q` is a least-squares slope through
   five `(M, Δp/p̄)` pairs at `N = 64`. The two ungated resolutions (`N = 32`,
   `N = 128`) are reported alongside precisely so that a reader can see whether
   `q` is a property of the scheme or of `N = 64`; they are not an independent
   confirmation, since they share the scheme, the mesh family and the code.
8. **The fit is not robust-weighted.** A single bad point moves `q`. The
   per-Mach table is printed in full so the fit can be re-derived or re-fitted
   by hand from the committed records, and `sweep.py --merge-only` re-evaluates
   every band from the raw JSONL independently of the Rust binary's own gate —
   a disagreement between the two shows up rather than passing silently.
9. The implementation and this harness were produced with AI assistance. The
   checks available are: the initial conditions verified against their governing
   equations by the binary's unit tests, the independent re-evaluation of every
   band by `sweep.py` from the raw records, the primary-source equation numbers
   above, and review. That is not a claim of broad solver verification.

10. **THE LOAD-BEARING WEAKNESS: A1 passed, and its reach is ~`M = 3e-4`.** The
   gated quantity is the *total* pressure fluctuation, and this initial
   condition is well prepared, so the correct `O(M²)` scaling is present at
   `t = 0` and the flow is steady. A1 therefore measures a spurious `O(M)` mode
   only once that mode exceeds the `γM²` pedestal. These numbers bound such a
   mode at `|C| ≲ 4.2e-4` and put the cross-over at `M ≈ 3e-4`, ~10× below the
   lowest point run. **A1's PASS means "no `O(M)` mode above that bound in this
   configuration", not "this scheme is low-Mach consistent".** Anyone citing
   this gate must carry that qualifier with it. The quantity that would be
   sensitive without the pedestal — the excess over `γM²` — is reported but
   deliberately **not** gated, because no band for it was declared before the
   run and inventing one from these numbers is the band-fitting this benchmark
   exists to refuse.
11. **A pre-registered prediction of this benchmark was wrong.** The reference
   section predicted `q ≈ 1` and a FAIL of A1; the measurement is `q = 2.02` and
   a PASS. The prediction is left in place rather than quietly edited. What that
   costs the benchmark is the main thing it thought it was testing: it does not
   reproduce RR-3160 Fig. 3 on this solver, and it does not establish why,
   because the configurations differ in mesh family, boundary treatment, flow
   topology and integration length all at once. No single-cause explanation is
   asserted here, and the controlled comparison that would isolate one was not
   run.

12. **Two architectures now, but only one of them ran the whole declared set.**
   All eight `aarch64-apple-darwin` reproductions are on the two Mac minis, and an
   `x86_64-unknown-linux-gnu` cross-check has now been run — see
   [_Cross-architecture_](#cross-architecture-the-gated-row-reproduces-on-x86_64-linux).
   **The gated verdicts reproduce and `q` agrees to 3-4 significant figures**, so
   the claim is no longer hostage to one target's `libm`. What is still weak: the
   x86_64 side is **one run on one host**, not eight; `1` of its `15` runs hit the
   `--max-secs` cap and is WITHHELD, so the x86_64 side of the *full declared set*
   has no verdict (the gated row is complete — the truncated run is an ungated
   robustness point); and two targets is not a survey of compilers or of
   `-march` settings. **The x86_64 side was also not re-run on run 7's base.** The
   58-commit delta that run 7 measured is the one that deletes
   `SolverConfig::muscl`, so the committed `results/x86/` set was produced by a
   binary built from a *different* source tree than the committed `aarch64` set.
   Everything that delta does to this benchmark is now measured on `aarch64` and
   moved nothing, which is why the cross-architecture claim is still quoted — but
   it is a claim about two targets at two different bases, and saying so is
   cheaper than implying otherwise. Re-running it is a FOLLOWUP. **Four further
   bases have landed since**, so the `aarch64` side is now five bases ahead of
   the `x86_64` side rather than one; the gap is a merge-order artefact and not a
   disagreement, but it is wider than when this paragraph was first written, and
   two of those bases move code under this case — run 10 the **FIELD pin**, run
   11 `crates/cfd_boundary` — so the `x86_64` set was built against a different
   `field_core` and a different `cfd_boundary` as well as a different
   `cfd_solver`.

Membership, references and bands for the whole set are declared in
[`validation/manifest.toml`](../../validation/manifest.toml);
[`examples/VALIDATION.md`](../VALIDATION.md) is the index.

---

<!-- SWEEP:BEGIN - generated by sweep.py; edit the prose outside this block -->

## Measured result

Run on: Elizabeths-Mac-Mini-2 (aarch64-macos). 15 runs, 128,811 RK3 steps total, 25.1 core-minutes. Every number below was produced by `sweep.py`, which re-evaluates each band from the raw JSONL records independently of the Rust binary's own gate.

**Scope: case 1 only.** Case 2 (the Gresho rotating-vortex ladder) is declared in `gresho.toml` and was **not run** — see [_Case 2 ... WITHHELD_](#case-2--the-gresho-rotating-vortex-at-low-mach-withheld).

### Case 1 - low-Mach asymptotic scaling (Taylor-Green, periodic)

![case 1](plots/asymptotic.png)

Gated row: group `gated`, N = 64, t_final = 1, identical at every Mach number.

| M | dp/p at t=0 | dp/p at t_final | L2 velocity error | Ekin(T)/Ekin(0) | RK3 steps | wall s | host |
|---|---|---|---|---|---|---|---|
| 0.003 | 1.2539e-05 | 1.1300e-05 | 1.1665e-02 | 0.998617 | 25,491 | 79.1 | Elizabeths-Mac-Mini-2 (aarch64-macos) |
| 0.01 | 1.3933e-04 | 1.4577e-04 | 1.1488e-02 | 0.998647 | 7,666 | 23.1 | Elizabeths-Mac-Mini-2 (aarch64-macos) |
| 0.03 | 1.2539e-03 | 1.2771e-03 | 1.0864e-02 | 0.998623 | 2,573 | 7.8 | Elizabeths-Mac-Mini-2 (aarch64-macos) |
| 0.1 | 1.3933e-02 | 1.4214e-02 | 9.5587e-03 | 0.998576 | 791 | 2.4 | Elizabeths-Mac-Mini-2 (aarch64-macos) |
| 0.3 | 1.2539e-01 | 1.2595e-01 | 1.3688e-02 | 0.998740 | 283 | 0.7 | Elizabeths-Mac-Mini-2 (aarch64-macos) |

Wall times are **not** comparable across hosts and were measured under contention from other fleet jobs; they are reported for cost, not performance.

- **A1** pressure-fluctuation exponent `q` in `dp/p ~ M^q`: measured **2.0169**, band [1.8, 2.2] -> **PASS**
- **A2** velocity-error exponent `s` in `L2(u) ~ M^s`: measured **0.0112**, requires `s >= -0.2` -> **PASS**
- **A3** worst relative L2 velocity error 1.3688e-02, limit 0.5 -> **PASS**

#### What A1 is and is not sensitive to (reported, not gated)

A1 fits the **total** fluctuation `(p_max - p_min)/p̄`. This initial condition is deliberately *well prepared*: at `t = 0` that quantity is exactly `γM²`, so the physically correct `O(M²)` scaling is already present before a single step is taken, and because the vortex is a steady solution it stays. A spurious `O(M)` component is therefore measured on top of an `O(M²)` pedestal, and A1 can only see it once it exceeds that pedestal. The table below removes the pedestal.

| M | dp/p at t=0 (= γM²) | dp/p at t_final | excess | excess / γM² | implied bound on C |
|---|---|---|---|---|---|
| 0.003 | 1.2539e-05 | 1.1300e-05 | -1.2396e-06 | -0.0989 | 4.15e-04 |
| 0.01 | 1.3933e-04 | 1.4577e-04 | +6.4425e-06 | +0.0462 | 6.47e-04 |
| 0.03 | 1.2539e-03 | 1.2771e-03 | +2.3208e-05 | +0.0185 | 7.77e-04 |
| 0.1 | 1.3933e-02 | 1.4214e-02 | +2.8102e-04 | +0.0202 | 2.82e-03 |
| 0.3 | 1.2539e-01 | 1.2595e-01 | +5.5215e-04 | +0.0044 | 1.85e-03 |

**The excess is not even of one sign across the gated row**, so no exponent is fitted to it. That is itself the finding: the deviation from the well-prepared `γM²` pedestal is not a systematic `O(M)` mode here, it is at the level of this scheme's own truncation error on a smooth, well-resolved flow, and it changes sign.

**How much power A1 has, from these numbers.** A spurious mode of amplitude `C·M` (RR-3160 eq. 24) measured against a `γM²` pedestal appears as a relative deviation `C/(γM)`. Attributing the *whole* observed deviation to such a mode bounds `C` at each Mach number (last column); the tightest is **|C| ≲ 4.15e-04**. The same algebra puts the cross-over, where such a mode would finally overtake the pedestal, at `M ≈ C/γ ≈ 3.0e-04` — roughly 10× below the lowest Mach number run here, at ~10× the cost per point, since the step count goes as `1/M`. **So A1 passing is a real measurement with a quantified reach, not a demonstration that this scheme is low-Mach consistent in general.**

**Case 1 overall: PASS** 

#### Is the exponent a property of the scheme, or of N = 64? (not gated)

A fit over a shorter Mach range is not the same measurement as the gated one, so the range each row was fitted over is given explicitly.

| N | Mach numbers fitted | fitted q | fitted s | worst L2 velocity error |
|---|---|---|---|---|
| 32 | 0.3, 0.1, 0.03, 0.01, 0.003 (same range) | 1.9700 | -0.0168 | 2.6966e-02 |
| 64 (gated) | 0.3, 0.1, 0.03, 0.01, 0.003 | 2.0169 | 0.0112 | 1.3688e-02 |
| 128 | 0.3, 0.1, 0.03, 0.01, 0.003 (same range) | 2.0016 | 0.1162 | 1.1576e-02 |

<!-- SWEEP:END -->

### On hosts — this paragraph lives outside the generated block on purpose

`sweep.py` fans the 15 shards across both minis via `mac-run --host auto`; which
mini a shard lands on is whatever was free at dispatch. Over the eight
reproductions that placement has, without being arranged, covered **all three
possible shapes**, and the physics is identical in every one of them:

| run | placement | result |
|---|---|---|
| 4 | all 15 shards on **mini-1** | — |
| 5 | **split**: mini-2 took the single heaviest shard (`M = 0.003`, `N = 128`, 645 s — 56 % of the sweep's CPU in one run), mini-1 the other fourteen (505 s) | bit-identical to run 4 |
| 6 | all 15 shards on **mini-2** | bit-identical to run 5 |
| 7 | all 15 shards on **mini-2** again — the committed records; mini-1 was still unhealthy, so a two-Mac fan-out was **not available** for this run and is reported as such rather than claimed | bit-identical to run 6 |
| 8 | 14 of 15 shards on **mini-2**; mini-1 `BAD` for the third run running, and mini-2 saturated by other agents, so one gated shard never ran at all | **incomplete** — the 14 that ran are bit-identical to run 7's same 14 |
| 9 | **split**: **8 shards on mini-2** (including the single heaviest, `M = 0.003`, `N = 128`, 773.5 s) and **7 on mini-1**, which came back healthy part-way through the sweep after being `BAD` for runs 6, 7 and 8 | bit-identical to run 7 |
| 10 | **split**: **9 shards on mini-2** and **6 on mini-1**, both minis `OK` at dispatch for the first time in this series — and this time mini-1 took the single heaviest shard (`M = 0.003`, `N = 128`, 773.2 s), the reverse of run 9 | bit-identical to run 9 |
| 11 | all 15 shards on **mini-2**, the committed records. Both minis were `OK`, but mini-1 was at `active=5/4` with other agents' jobs throughout and `--host auto` never placed a shard there; the one priming build aimed at mini-1 was SIGTERMed (exit 143) while queueing. **This is a single-host run and is reported as one** — the two-Mac fan-out the goal asks for is run 10, one base earlier and bit-identical | bit-identical to run 10 |

Run 6 is the one that closes this: mini-1 had gone **unhealthy** by then
(`mac-run --status` reported `BAD  cargo -V failed/hung: timeout`), so the whole
sweep went to mini-2, giving the first single-host run on the mini that had
previously carried exactly 1 of 15 shards. Single-host mini-1, single-host mini-2
and the split run agree on all 240 non-volatile fields. **This measurement is
invariant to which of the two minis it ran on and to whether it was split** — and
that is now measured in all three configurations rather than inferred from two.

**mini-1 was still `BAD` at run 7, 70 minutes later**, with the same wedged
launcher — ssh answers, `cargo -V` hangs. That is a host fault needing a local
login, not something an agent can clear, so run 7 is a single-Mac sweep: the
15 shards ran 4-at-a-time on mini-2 in 1204 s of CPU. It is reported this way
because the goal called for both minis and only one was available; what is lost
is wall-clock, not coverage, since run 5 already measured the split placement.

**mini-1 came back during run 9, and the two-Mac fan-out the goal asked for
finally happened.** `mac-run --status` reported mini-1 `BAD` when run 9 was
dispatched, so the first shards all went to mini-2; part-way through the sweep
mini-1 started answering `cargo -V` again and `--host auto` began placing shards
there, giving 8 on mini-2 and 7 on mini-1 within one dispatch. Nobody did
anything to mini-1 — no reboot, no login, no power-setting change — so what
cleared the wedged launcher is unknown and is **not** claimed to be understood.
What matters for this benchmark is only that run 9 is the first *complete* sweep
whose shards were split across both hosts since run 5, and that it agrees with
the single-host runs field for field.

Placement is **not** cross-architecture evidence on its own — every one of the
ten reproductions is `aarch64-apple-darwin`. That hole is closed separately,
and only for the gated row, by the `x86_64-linux` run in the
[next section](#cross-architecture-the-gated-row-reproduces-on-x86_64-linux).

An earlier draft of this paragraph sat *inside* the `SWEEP:BEGIN`/`SWEEP:END`
block and was silently deleted the next time `sweep.py` regenerated it. It is
placed here, after the end marker, so that hand-written prose about the run cannot
be lost by re-running the harness — which is also why the marker comment says
"edit the prose outside this block".

### Cross-architecture: the gated row reproduces on `x86_64-linux`

Every one of the ten reproductions above is `aarch64-apple-darwin`, which left a
real hole: the initial condition is built from `sin`/`cos`, which are **not**
bit-specified across platforms, and the two builds differ in FMA contraction, so
nothing separated "a property of the scheme" from "a property of the Macs'
`libm`". The whole declared set was therefore run once more as a single serial
process on **elizabeth-hpc** (`x86_64-unknown-linux-gnu`, release, through the
build queue — never in the foreground), and compared with
[`x86_compare.py`](x86_compare.py), which re-derives every band on **each target
independently** so that what is compared is the gate's *decision*, not only its
digits.

**This is deliberately not a bit-for-bit comparison.** Across targets a
bit-for-bit comparison would be expected to fail and would say nothing when it
did. The agreement is quantified instead:

| quantity | `aarch64-apple-darwin` | `x86_64-unknown-linux-gnu` | verdict |
|---|---|---|---|
| **A1** `q` | **2.0169** | **2.0163** | both **PASS**, band `[1.8, 2.2]` |
| **A2** `s` | **+0.0112** | **+0.0114** | both **PASS**, requires `≥ −0.2` |
| **A3** worst `L2` | **1.3688e-02** | **1.3688e-02** | both **PASS**, limit `0.5` |

So **all three gated verdicts PASS on both targets**, which is the claim this
comparison exists to make: what agrees across the two architectures is the
gate's *decision*, re-derived independently on each, and not merely its digits.

Worst relative difference per recorded field, over the 14 runs untruncated on
both targets:

| field | worst relative difference | where |
|---|---|---|
| `dp_rel_initial` | **0** (exact everywhere) | — |
| `t_reached` | 2.8e-08 | `gated, M=0.003, N=64` |
| `rho_max` | 9.4e-08 | `robustness, M=0.01, N=32` |
| `rho_min` | 1.2e-07 | `robustness, M=0.003, N=32` |
| `ke_ratio` | 9.9e-06 | `gated, M=0.003, N=64` |
| `umax_ratio` | 7.1e-05 | `gated, M=0.003, N=64` |
| `vel_l2_err` | 1.2e-03 | `gated, M=0.003, N=64` |
| `dp_rel` | 3.5e-03 | `gated, M=0.003, N=64` |

and the **RK3 step counts are integer-identical in all 14**, which is the check
with the least room for luck in it: the CFL path is the same arithmetic on the
same grid, so a differing step count would mean the two targets had integrated
different problems.

Three things in that table are worth reading rather than skimming.
`dp_rel_initial` is **exactly** equal on both targets — it is a pure function of
the initial condition, so had `sin`/`cos` differed materially between the two
`libm`s it would have shown up here first and in isolation; it did not.
Every worst case sits at `M = 0.003`, the lowest Mach number, which is where the
signal is smallest and 25,491 steps of accumulated round-off has the most room to
show — i.e. the differences behave like round-off, not like a different scheme.
And the largest difference anywhere, 3.5e-03 in `dp_rel`, is ~100× smaller than
the `±0.2` width of the A1 band, which is why the verdicts are not close to
turning over.

**One run of the fifteen is WITHHELD on x86_64, and it is the honest half of this
result.** The `robustness, M = 0.003, N = 128` run hit the `--max-secs 1800` cap
at `t = 0.3019` of `1.0` after 15,390 steps — elizabeth-hpc is a shared box and
was carrying twenty other fleet jobs — so the binary recorded it
`"truncated": true` and **refused to report a verdict for the declared set**:

```
TRUNCATED: asymptotic M=0.003 N=128 hit the 1800 s wall-clock cap at
           t = 3.018791e-1 of 1.000000e0 (15390 RK3 steps); recorded as
           WITHHELD, not fitted
WITHHELD: 1 of 15 run(s) hit the --max-secs cap and are not measurements.
          The gate needs the whole declared set at full t_final.
```

That is the truncation discipline described under
[_The wall-clock cap_](#case-1--the-low-mach-asymptotic-scaling-test) doing its
job unprompted and against its own author's interest, and it bounds the claim
precisely: the **gated row (`N = 64`) is complete on both targets**, so A1/A2/A3
are genuinely cross-architecture; the *ungated* `N = 128` robustness row is not,
and no x86_64 verdict is claimed for the full declared set. The x86_64 records are
committed at
[`results/x86/asymptotic-all-x86_64-linux.jsonl`](results/x86/asymptotic-all-x86_64-linux.jsonl),
truncation flag and all, so the comparison re-runs from the tree with no Macs and
no cluster:

```
examples/bench_low_mach/x86_compare.py
```

### The merge prediction was tested, and it held — run 7, on a base that *does* touch the solver

The six base changes above were all argued, then measured. The seventh was
different and deserves its own section, because for one commit this document
carried a **prediction and nothing else**, clearly labelled as one.

When this branch was otherwise finished, `main` had moved a further **58
commits**, and — unlike the earlier five no-op deltas — that one **does** touch
`crates/cfd_solver`. Both minis were unavailable at that moment (mini-1
unhealthy, mini-2 saturated), so the delta was *read* and what it would do was
written down in advance:

1. **It will fail to compile, at `main.rs:487`.** `SolverConfig` has **deleted
   its `muscl: bool` field** and gained `#[serde(deny_unknown_fields)]`, and this
   benchmark passed `muscl: true` in a struct literal. **The fix is to delete
   that one line, and nothing else.**
2. **That fix cannot change any number here.** On the old base
   `SolverConfig::muscl` was *written* at every construction site and **read
   nowhere** — which is the defect the upstream goal deleted it for. This
   benchmark's second-order reconstruction comes from the **flux plugin**,
   `MusclPlugin::<UniformMesh>::hllc().with_limiter(limiter)` at
   `main.rs:466`/`481`, which the delta does not touch.
3. Neither `asymptotic.toml` nor `gresho.toml` has a `[solver]` section, so
   `deny_unknown_fields` has nothing to reject here.
4. The rest of the delta is a new **opt-in** `time_target` module no schedule
   here installs, plus clippy rewrites of loops into iterator form.

**All four held, and items 1-2 were tested rather than trusted.** `SolverConfig`
on the merged base is `{ cfl, fixed_dt, viscous }` and documents at length why
reconstruction order is a plugin choice and not a config bool; deleting the one
line was the entire source change the merge needed; `cargo build --release -p
dev_field_efvm --bin bench_low_mach` then compiled clean on mini-2; and **run 7
is the full 15-shard sweep on that merged base**, which came back
**bit-identical in physics to run 6** — 240 scalar fields *and* all 15
`ke_history` series equal, `plots/asymptotic.png` and `results/gate.log` both
byte-identical, `q = 2.0169` / `s = +0.0112` / worst `L2 = 1.3688e-2` unchanged
to every printed digit.

**The prediction is left above in full, including the parts that were easy.** It
is the fourth time in this document that an argument from "the diff cannot reach
this benchmark" has been followed by the measurement that settles it, and the
only reason any of those arguments is worth reading is that none of them was
allowed to stand alone.

**What is new in run 7 and was not available for runs 1-6:** the comparison is no
longer an ad-hoc script described in prose. It is
[`rerun_compare.py`](rerun_compare.py), committed here, which matches two record
sets on `(case, group, mach, n)`, fails on a key-set disagreement, refuses a
cross-target comparison outright, and compares every field for **exact** equality
except `wall_s` and `host`. Its output for run 7 against run 6, verbatim:

```
compared 240 scalar fields and 15 ke_history series over 15 matched records
excluded as volatile: wall_s, host
core-minutes  old: 17.1   new: 20.1

VERDICT: every compared field is bit-identical
```

The `240` in this document's older paragraphs was a hand count; it is now a
number the script prints, and the 15 kinetic-energy histories it also compares
were never in that figure at all.

### The eighth base change could not reach the solver, and the eighth sweep did not finish — both are recorded

`main` moved an **eighth** time while this branch waited for review, to
`origin/main` `9d2bc18` (`bench_amr_interface_order` and its registry wiring).
This section exists because the eighth re-measurement is the first one in this
document that was **dispatched and did not complete**, and the entry now rests
partly on a diff instead of entirely on a sweep. That is weaker than runs 1-7 and
is written down as such rather than smoothed over.

**What the base change is.** The whole of the delta under `crates/` is a
**13-line doc comment** — no code:

```
git diff --stat 10ed87a 9d2bc18 -- crates/
 crates/cfd_solver/src/lib.rs | 13 +++++++++++++
 1 file changed, 13 insertions(+)
```

and those 13 lines are a `///` block on `MusclSlopes` recording what
`bench_amr_interface_order` measured about MUSCL order across a 2:1 AMR seam.
The rest of the delta is that benchmark's own `examples/` tree, `tools/registry.py`
and the two shared registry files. **Unlike run 7's base, this one contains no
executable change that could reach this benchmark**, and that is a claim about
the diff, checkable by the command above.

**The merge was not clean, and the conflict is worth naming**, because it is the
failure mode `tools/registry.py check` was built for. `validation/manifest.toml`
and `validation/run.sh` both say in prose how many entries carry
`run_by_run_sh = false` and why. On `main`, `bench_amr_interface_order` had
written **"SEVEN"**, counting itself as the seventh; on this branch,
`low_mach_asymptotic_scaling` had written **"SEVEN"**, counting itself. Both
sentences were true where they were written and jointly wrong, and the merge put
them side by side. The resolution keeps **both** exception paragraphs and makes
the count **EIGHT** in all three places the checker compares — the manifest's
prose, the manifest's `grep -c` line, and `run.sh`'s copy of that line — and
`grep -c '^run_by_run_sh = false' validation/manifest.toml` now returns 8.

**Run 8 was dispatched with the same invocation as runs 6 and 7**
(`--no-fallback-local --mac-wait 1500 --max-secs 1800`), and **13 of its 15
shards completed. The two that did not are the two lowest-Mach shards of the
GATED row** — `M = 0.003` and `M = 0.01` at `N = 64` — which both exited
`mac-run` code **75**, "no usable Mac within `--mac-wait`":

```
WARNING: 2 shard(s) exited non-zero: [('asymptotic-gated-m0.003-n64', 75, 'mac'),
                                      ('asymptotic-gated-m0.01-n64', 75, 'mac')]
asymptotic: the gated group "gated" is missing 2 declared run(s): [('gated', 0.003, 64), ('gated', 0.01, 64)]
  The A1/A2 exponents are fits across the whole declared Mach range; refusing rather than fitting a shorter range under the same band.
```

mini-1 was `BAD` for the third reproduction running — the same wedged launcher,
`cargo -V` hangs — and mini-2 sat at `active=4/4` (briefly `5/4`) for the entire
window, held by other agents' jobs.

**Those two shards were then retried twice, and one of them landed.** A first
retry of only those two waited 20 minutes without ever being given a slot and was
killed. A second, serial retry got a slot for `M = 0.003, N = 64` — the most
expensive run in the gated row, 25,491 steps, 80.0 s — which came back
**bit-identical to run 7's** on all 17 non-volatile fields and its whole
`ke_history`, with only `wall_s` moving (74.6 s to 80.0 s). The last shard,
`M = 0.01, N = 64`, then waited a further 35 minutes across that retry without a
slot and was killed at the end of the time budget. **So one shard of fifteen —
`gated, M = 0.01, N = 64` — has no run on base 8 at all**, after roughly 55
minutes of trying across two attempts. Nothing of this benchmark's was left
running on either mini. **`sweep.py` refusing the shorter fit is the designed behaviour working
against its author's convenience:** A1 and A2 are log-log fits across the whole
declared Mach decade, and a `q` fitted over `M = 0.3 … 0.03` is a different
measurement that must not be scored against a band declared for five points.

**So run 8 is INCOMPLETE and is not counted as an eighth reproduction**, for two
separate reasons and not one: a shard is missing, *and* the 14 that exist came
from two dispatches rather than one sweep, which this document has already
refused to call a single measurement once before (see the killed first attempt at
run 6). What it gives, and what it does not:

- **It does give** 14 of the 15 shards, which are **bit-identical to run 7's
  same 14** — `rerun_compare.py` over the matching subsets, 224 scalar fields and
  14 `ke_history` series, zero mismatches:

  ```
  compared 224 scalar fields and 14 ke_history series over 14 matched records
  excluded as volatile: wall_s, host
  core-minutes  old: 19.7   new: 23.4

  VERDICT: every compared field is bit-identical
  ```

  That covers the **whole** `N = 32` and `N = 128` robustness ladder and **four of
  the five** Mach numbers of the gated row, including the most expensive one.
  13 of those 14 came from the sweep and 1 from the targeted retry, which is why
  the set is quoted shard by shard and never as a sweep. The 13 records are committed at
  [`results/run8-incomplete/`](results/run8-incomplete/) with a
  [`WHY.md`](results/run8-incomplete/WHY.md) saying what they are not, so that
  comparison re-runs from the tree with no Macs; `sweep.py` globs
  `results/*.jsonl` **non-recursively**, so nothing in that subdirectory can ever
  be picked up by the gate, the plot or the index.
- **It does not give** a verdict. The gated row is 4 of 5 points, so no `q`, no
  `s` and no A1/A2 verdict comes from run 8 at all, and none is quoted. One
  missing point out of five is still a different fit, and the band was declared
  for five.

**The committed records are still run 7's, unchanged**, and what *was* verified
on the merged base is that the gate re-derives from them with no compute:
`sweep.py --merge-only` on `9d2bc18` rewrote `plots/asymptotic.png` and
`results/gate.log` **byte-identically** (same md5 before and after) and spliced a
`SWEEP:BEGIN` block identical to the committed one, printing `q = 2.0169`,
`s = 0.0112`, worst `L2 = 1.3688e-02`, `OVERALL: PASS`. The release binary also
still builds on the merged base (`cargo build --release --bin bench_low_mach`,
clean on mini-2).

**One thing on this base is broken and is NOT this benchmark's doing, stated so a
reviewer does not spend time on it.** `tools/registry.py index` — the generator
that produces this row in [`examples/VALIDATION.md`](../VALIDATION.md) from
[`bench.toml`](bench.toml) — **refuses to run at all on pristine `origin/main`
`9d2bc18`**:

```
FATAL: examples/bench_prandtl_meyer/ is a benchmark with no bench.toml registry fragment,
       so the index would not know it exists
```

That was checked in a clean worktree of `origin/main` with none of this branch's
files in it, so it is pre-existing: `bench_prandtl_meyer` landed before the
per-bench-registry convention and has no fragment. The consequence here is
narrow and is disclosed rather than worked around — this benchmark's
`VALIDATION.md` row could not be **regenerated**, so the run-8 sentence was
appended to `bench.toml`'s `result` template **as literal text** and the
identical literal text was appended to the row in `VALIDATION.md`, which is why
the two still agree character for character and why a later successful
`registry.py index` will reproduce the row rather than rewrite it. Fixing
`bench_prandtl_meyer` is somebody else's goal and is emitted as a FOLLOWUP, not
done here.

**The honest summary of this section:** for the first time in eight base changes,
"the base moved and the physics did not" is supported by a diff plus 14 of 15
shards across two dispatches, not by a completed sweep. The diff is unusually strong evidence — a doc
comment cannot change a number — but it is not the same kind of evidence, and the
next person who touches this benchmark should re-run the full 15 when both minis
are healthy.

**That FOLLOWUP is now closed, and not by this section.** `main` moved a ninth
time, the full 15 were re-run on it, and both minis took shards — so base 8's
missing shard is no longer the newest state of this benchmark. Base 8 and its
incomplete sweep are kept above because the record of a sweep that did not finish
is worth more than its deletion, and because `results/run8-incomplete/` is still
the evidence for the only claim base 8 supports. The current measurement is
[run 9](#the-ninth-base-change-adds-a-flux-scheme-and-the-ninth-sweep-completed-on-both-minis).

### The ninth base change adds a flux scheme, and the ninth sweep completed on both minis

`main` moved a **ninth** time, and this one is different in kind from bases 3-6
and from base 8: its `crates/` delta contains **new executable code in
`crates/cfd_riemann`**, the crate this benchmark's numerical flux comes from.

```
git diff --stat 9d2bc18 origin/main -- crates/
 crates/cfd_diag/Cargo.toml                       |   2 +-
 crates/cfd_diag/README.md                        |  83 ++-
 crates/cfd_diag/src/convergence.rs               | 425 ++++++++++++
 crates/cfd_diag/src/lib.rs                       |  47 +-
 crates/cfd_diag/tests/convergence.rs             | 390 +++++++++++
 crates/cfd_riemann/src/ausm.rs                   | 788 +++++++++++++++++++++++
 crates/cfd_riemann/src/lib.rs                    |  12 +-
 crates/cfd_solver/src/lib.rs                     |  22 +
 crates/cfd_solver/tests/sod_exact_convergence.rs | 151 ++++-
 9 files changed, 1895 insertions(+), 25 deletions(-)
```

What landed is **AUSM⁺-up** (Liou, *JCP* **214**:137–170, 2006) as
`cfd_riemann::AusmPlusUp`, reached through two new constructors,
`FluxPlugin::ausm_plus_up(m_co)` and `MusclPlugin::ausm_plus_up(m_co)`, plus a
convergence-fitting module in `cfd_diag`.

**The argument from the diff, stated so it can be checked and then not relied
on.** Every line of it is *additive*: `cfd_riemann/src/lib.rs` gains `mod ausm;`
and a re-export, `cfd_solver/src/lib.rs` gains two constructor functions, and no
existing flux, reconstruction, time-step or boundary path is edited. This
benchmark runs `MusclPlugin::hllc()` with monotonized-central slopes
(`scheme=hllc+MUSCL(mc)` in every record), so on the diff it cannot reach the new
code. That is the same shape of argument bases 3-6 rested on — and this benchmark
measures it anyway, which is the only reason the agreement is reportable.

**Run 9: 15 of 15 shards, one dispatch, nothing truncated.** Dispatched with the
invocation runs 6-8 used (`--jobs 2 --mac-wait 1500 --no-fallback-local
--max-secs 1800`); every shard exited 0 and every shard ran on a Mac
(`shards: 15 on a Mac, 0 local`). 128,811 RK3 steps, 20.7 core-minutes,
0 truncated. Placement split 8/7 across mini-2 and mini-1 — see
[_On hosts_](#on-hosts--this-paragraph-lives-outside-the-generated-block-on-purpose).

Against run 7's committed records, by the committed comparison script:

```
examples/bench_low_mach/rerun_compare.py <run-7 records>

compared 240 scalar fields and 15 ke_history series over 15 matched records
excluded as volatile: wall_s, host
hosts  old: Elizabeths-Mac-Mini-2
hosts  new: Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2
core-minutes  old: 20.1   new: 20.7

VERDICT: every compared field is bit-identical
```

`plots/asymptotic.png` (MD5 `c148c5f7d59975ea1631241fa9688b2c`) and
`results/gate.log` (MD5 `6f3093ce6ffd3ce8d0dc7d6ad3d10b3f`) came back
**byte-identical**, and the independent re-gate printed `q = 2.0169` in
`[1.8, 2.2]`, `s = +0.0112`, worst `L2 = 1.3688e-02` and `OVERALL: PASS`. The
only fields that moved anywhere in the tree are `wall_s` and `host`.

**What this base does NOT establish, and what it opens.** AUSM⁺-up is exactly the
class of scheme this benchmark's pre-run prediction said would be needed — a
low-Mach-corrected flux — and it is now in the tree with
[its own benchmark](../bench_ausm_plus_up/README.md), whose arm (A) gates a
*different* low-Mach property (the ratio of stationary-vortex velocity error
between `M = 0.01` and `M = 0.1`). **Nothing here was run with it.** This
benchmark's binary has no flux selector and every record says
`scheme=hllc+MUSCL(mc)`; re-running A1/A2/A3 under `--flux ausm` would be a new
measurement of a different scheme and is a FOLLOWUP, not a result of run 9.

**A TENTH base landed while this was being written, and it contains no code at
all.** `origin/main` moved to `6c11274` (`bench_oblique_shock`'s `M = 5` row
floor) and `git diff --stat b502219 origin/main -- crates/ Cargo.toml Cargo.lock`
is **empty** — the whole delta is that benchmark's own `examples/` tree plus the
two shared registry files, so there is not one line of compiled code in it. The
merge was clean. No re-run is claimed for base 10 and none is needed: what was
checked is that the gate still re-derives from the committed records with no
compute (`sweep.py --merge-only` leaves `plots/asymptotic.png`,
`results/gate.log` and the spliced README block **byte-identical**, the working
tree clean), that `row_check.py` still matches the regenerated row, and that
`registry.py`'s `check_skips()` reports no errors on the ten-way exemption count.
Base 9 remains the base the measurement was made on, and this paragraph exists so
that the distinction between "re-measured" and "argued from an empty diff" stays
visible instead of being blurred by a tenth row in the table.

**The same base change made this benchmark a duplicate, and that is recorded
rather than fixed here.** Base 9 also added `crates/cfd_diag/src/convergence.rs`
and `examples/_sweeplib/convergence.py`, and both ship a `log_log_slope(xs, ys)`
— a least-squares slope in log-log — whose doc comment names "a physical
parameter such as a Mach number" as a use. That is exactly what A1 and A2 are.
This benchmark has carried its own copy in both languages since before that
landed: `main.rs:582` and `sweep.py:303`, each the raw normal-equation form
`(m·Σxy − Σx·Σy)/(m·Σxx − (Σx)²)`, against the substrate's mean-centred form plus
assertions on length, positivity and distinct abscissae.

**Swapping them in is safe and was measured, not assumed, but is deliberately not
done in this change.** On the five committed gated records the two forms give

| quantity | raw normal-equation form (used here) | mean-centred form (`cfd_diag`) | difference |
|---|---|---|---|
| A1 `q` | `2.0169349826272347` | `2.0169349826272325` | `2.2e-15` |
| A2 `s` | `0.011157440709853216` | `0.011157440709853498` | `2.8e-16` |

i.e. they agree far below the 4 decimals `results/gate.log` prints, so the
substitution cannot move a gated verdict on this data. It is still a FOLLOWUP and
not this change: replacing the fit would rewrite the one function every gated
number in this benchmark passes through, and the right moment for that is a
commit whose whole job is the swap and whose evidence is a re-run, not a commit
that is already re-measuring a new base. The duplication is named here so that
the next person finds it from this README instead of from `atlas similar`.

**Three things in the shared registry are broken on this base and are not this
benchmark's doing.** `tools/registry.py index` — the generator that produces this
benchmark's row in [`examples/VALIDATION.md`](../VALIDATION.md) from
[`bench.toml`](bench.toml) — still refuses to run, now for three independent
reasons, all three verified in a clean worktree of pristine `origin/main` with
none of this branch's files in it:

```
FATAL: examples/bench_prandtl_meyer/ is a benchmark with no bench.toml registry fragment,
       so the index would not know it exists
FATAL: examples/bench_sedov_blast/bench.toml row 'bench_sedov_blast': value 'drift100':
       'sweep.py:BANDS.G5_energy_drift' does not resolve in sweep.py
FATAL: examples/bench_stokes_first/bench.toml row 'stokes_first': quote 'n_checks_passed':
       examples/bench_stokes_first/README.md does not contain '70 of 71'
```

(The second and third only surface once the first is set aside, which is how they
were found.) The consequence here is the same as at base 8 and is handled the same
way: this row is maintained **by hand as the literal text `bench.toml` would
emit**, so a later successful `index` reproduces it rather than rewriting it. That
agreement is no longer asserted — [`row_check.py`](row_check.py) calls
`registry.py`'s own `row_text()` on this one fragment and compares the rendered
cell with the committed line character for character:

```
examples/bench_low_mach/row_check.py
OK: the committed examples/VALIDATION.md row is byte-identical to what bench.toml renders (3334 chars)
```

That is the check the three broken fragments above stop the whole-tree generator
from making, narrowed to the one row this benchmark owns. It is explicitly **not**
a replacement for `registry.py check`, which also catches a manifest entry with no
row and a row with no manifest entry, and which this script cannot see. Fixing those three fragments belongs to the benchmarks that
own them and is emitted as FOLLOWUPs.

### The tenth base change moves the FIELD pin, and is the first one that edits the mesh this case runs on

`main` moved a **tenth** time, to `8b1269a`. Measured from the branch point, its
`dev_field_efvm` delta looks like the smallest of the ten:

```
git diff --stat 6c11274 origin/main
 Cargo.lock |   8 +-
 Cargo.toml |  10 +-
 README.md  | 410 +++++++++++++++++++++++++++++++++++++++++++++++++++++---
 3 files changed, 392 insertions(+), 36 deletions(-)
```

**No `crates/` change at all** — which is why bases 3-6's argument would have
dismissed it, and why it is in fact the **largest** base change in the series.
The eight-line `Cargo.lock` move is the whole of it: the FIELD pin goes
`8732e02` → `2d9e56c8`, and behind that revision pair is

```
git -C ~/projects/field diff --stat 8732e027 2d9e56c8 -- 'crates/*/src/*'
 crates/field_amr/src/lib.rs           |  215 +++-
 crates/field_core/src/halo.rs         |  727 ++++++++++-
 crates/field_core/src/hierarchy.rs    |  402 +++++-
 crates/field_core/src/invariance.rs   |  370 ++++++
 crates/field_core/src/lib.rs          |   27 +-
 crates/field_core/src/plugin.rs       |   80 +-
 crates/field_core/src/uniform.rs      | 2281 +++++++++++++++++++++++++++++++--
 crates/field_core/src/verify.rs       |  879 +++++++++++++
 crates/field_p4est/src/forest.rs      |   69 +
 crates/field_p4est/src/lib.rs         |   12 +-
 crates/field_p4est/src/mesh.rs        |   10 +-
 crates/field_p4est/src/partition.rs   |   16 +-
 crates/field_transfer/src/identity.rs | 1367 ++++++++++++++++++++
 crates/field_transfer/src/lib.rs      |   17 +
 14 files changed, 6268 insertions(+), 204 deletions(-)
```

Two of those files are directly under this measurement.
`field_core/src/uniform.rs` (+2,281) is the **structured uniform mesh this case
runs on** — the 64×64 periodic box and its cell/face iteration.
`field_core/src/halo.rs` (+727) is the **periodic halo exchange**, which is the
only inter-cell communication a fully periodic case has; this benchmark has no
boundary condition precisely so that the halo is the one thing carrying
periodicity, so a change there is a change to its mesh plumbing.

**This base is therefore not argued about, it is measured — and unlike bases 3-6
there is no additivity argument available to lean on.** The FIELD delta has
**204 deletions**, so it is not purely additive, and nothing here claims to have
audited which of those lines this case reaches. The claim is only the
measurement: rebuilt on mini-1 and mini-2 at FIELD `2d9e56c8` (confirmed in the
remote `Cargo.lock` on both hosts before dispatch), the sweep came back

```
examples/bench_low_mach/rerun_compare.py <run-9 records>

compared 240 scalar fields and 15 ke_history series over 15 matched records
excluded as volatile: wall_s, host
hosts  old: Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2
hosts  new: Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2
core-minutes  old: 20.7   new: 20.3

VERDICT: every compared field is bit-identical
```

`plots/asymptotic.png` (MD5 `c148c5f7d59975ea1631241fa9688b2c`) and
`results/gate.log` (MD5 `6f3093ce6ffd3ce8d0dc7d6ad3d10b3f`) came back
**byte-identical** for the third base running, and the independent re-gate
printed `q = 2.0169` in `[1.8, 2.2]`, `s = +0.0112`, worst `L2 = 1.3688e-02`
and `OVERALL: PASS`. 15 of 15 shards, one dispatch, every shard on a Mac
(`shards: 15 on a Mac, 0 local`), 0 truncated, 128,811 RK3 steps,
20.3 core-minutes, split 9 on mini-2 / 6 on mini-1.

**What this does and does not add.** It adds the one thing the series was
missing: every earlier reproduction held the mesh substrate fixed and varied
only `dev_field_efvm`'s own crates, so "the base moved and the physics did not"
had never been tested against a FIELD change. It is now, once. It does **not**
show that this case is insensitive to FIELD in general — one revision pair is
one data point, and a FIELD change that moved the uniform mesh's cell ordering
or its halo width would be expected to move the last digits even where the
physics is unchanged. That it did not move them *here* is the measurement, and
the reason it is worth a section rather than a sentence.

### The eleventh base change edits `cfd_boundary`, and the eleventh sweep landed on one mini

`main` moved an **eleventh** time, to `c9736b6`, 30 commits on from base 10.
Its `crates/` delta is the second-largest of the eleven and the only one whose
deletions sit in a crate this benchmark links:

```
git diff --stat 8b1269a c9736b6 -- crates/
 crates/cfd_boundary/src/lib.rs                   | 228 +++++++++++++++++++----
 crates/cfd_output/Cargo.toml                     |   6 +
 crates/cfd_output/src/movie.rs                   |   6 +
 crates/cfd_output/src/residual.rs                |   7 +
 crates/cfd_solver/src/positivity.rs              |   9 +
 crates/cfd_solver/tests/sod_exact_convergence.rs |  15 ++
 crates/cfd_solver/tests/time_target_landing.rs   |  12 ++
 7 files changed, 242 insertions(+), 41 deletions(-)
```

All 41 deletions are in `crates/cfd_boundary/src/lib.rs` (+187 / −41), which
unblocks periodic MPI in the boundary crate. **The argument says it cannot
matter and the argument is unusually strong here**: this case declares *no
boundary condition at all* — that is the whole point of choosing a fully
periodic vortex, set out in
[_Why there is no boundary condition anywhere in this measurement_](#why-there-is-no-boundary-condition-anywhere-in-this-measurement) —
and every shard runs on one rank, so neither the boundary dispatch nor the MPI
path it unblocks is entered. It is measured anyway, for the same reason bases
3-6 were: the argument is about the code, and the record is about the numbers.

```
examples/bench_low_mach/rerun_compare.py <run-10 records>

compared 240 scalar fields and 15 ke_history series over 15 matched records
excluded as volatile: wall_s, host
hosts  old: Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2
hosts  new: Elizabeths-Mac-Mini-2
core-minutes  old: 20.3   new: 25.1

VERDICT: every compared field is bit-identical
```

`plots/asymptotic.png` (MD5 `c148c5f7d59975ea1631241fa9688b2c`) and
`results/gate.log` (MD5 `6f3093ce6ffd3ce8d0dc7d6ad3d10b3f`) came back
**byte-identical for the fourth base running**, and the independent re-gate
printed `q = 2.0169` in `[1.8, 2.2]`, `s = +0.0112`, worst
`L2 = 1.3688e-02` and `OVERALL: PASS`. 15 of 15 shards, one dispatch, every
shard on a Mac (`shards: 15 on a Mac, 0 local`), 0 truncated, 128,811 RK3
steps. `cargo test --release --workspace` on this base, on mini-2:
**229 passed, 0 failed, 3 ignored**.

**Two things about run 11 that are worse than run 10, and are reported rather
than smoothed over.** First, **it is a single-host run**: all 15 shards went to
mini-2 because mini-1 sat at `active=5/4` with other agents' jobs for the whole
dispatch and `--host auto` never placed a shard there — the priming build aimed
at mini-1 was SIGTERMed (exit 143) while still queueing for a slot. The
two-Mac fan-out this goal asks for is **run 10**, one base earlier and
bit-identical; placement across all three shapes is covered by the series, not
by this run. Second, **25.1 core-minutes against run 10's 20.3** for identical
work: the heaviest shard (`M = 0.003`, `N = 128`) took 903.2 s here against
773.2 s there, under four other agents' jobs on the same mini. That is
contention, which is exactly why `wall_s` is excluded from the comparison and
why no performance claim is made anywhere in this benchmark.

**This is where the series stops, by decision.** `main` has not stopped
moving — it moved 30 commits under this branch while run 10 was being written
up. Ten reproductions now span a `cfd_solver` edit, a new flux scheme in
`cfd_riemann`, a FIELD substrate bump that rewrote `field_core`'s uniform mesh
and halo, and a `cfd_boundary` rewrite, and not one of them moved a digit of
the physics. A twelfth merge is a merge-order question for whoever lands this
branch, not a measurement anyone should expect to learn from.

## Reproduction, and what was corrected after the first run

Reproduced end-to-end **ten times on ten different bases**, and the physics
has not moved once. A **ninth** dispatch, on the eighth base, **did not
complete** — 14 of 15 shards across two dispatches, the missing one in the gated
row, so no verdict is claimed from it; it has
[its own section](#the-eighth-base-change-could-not-reach-the-solver-and-the-eighth-sweep-did-not-finish--both-are-recorded)
and is **not** counted among the ten. (So the run numbers and the reproduction
count part company at run 8: there have been eleven dispatches and ten
reproductions.) Every re-run was forced by the base changing under the
branch — `main` moved eleven times during this work, because other agents were
landing into the same repo — and none was done for reassurance. Four of the
eleven bases carry executable changes to code this benchmark compiles against:
base 7, which edits `crates/cfd_solver`; base 9, which adds a **new flux
scheme** to `crates/cfd_riemann`; base 10, which moves the **FIELD pin**
and so edits `field_core`'s own structured mesh and halo exchange; and base 11,
which **rewrites** 41 lines of `crates/cfd_boundary`. Each has its own
section —
[run 7](#the-merge-prediction-was-tested-and-it-held--run-7-on-a-base-that-does-touch-the-solver),
[run 9](#the-ninth-base-change-adds-a-flux-scheme-and-the-ninth-sweep-completed-on-both-minis),
[run 10](#the-tenth-base-change-moves-the-field-pin-and-is-the-first-one-that-edits-the-mesh-this-case-runs-on),
[run 11](#the-eleventh-base-change-edits-cfd_boundary-and-the-eleventh-sweep-landed-on-one-mini)
— and between them they settle the question bases 3-6 and 8 could only narrow.
**The series stops here by decision, not because `main` stopped moving.** Ten
reproductions across a solver edit, a new flux scheme, a FIELD substrate bump
and a boundary-condition rewrite have not moved a digit; a twelfth merge would
be a merge-order question for the reviewer, not a new measurement.

| run | base it was measured on | core-minutes | physics |
|---|---|---|---|
| 1 | the predecessor branch's tree (`auto/cfd-efvm-low-mach-accuracy-gresho`) | 19.4 | — |
| 2 | a `main` carrying the CFL unification + the conservative viscous energy flux | 18.3 | bit-identical to run 1 |
| 3 | `origin/main` `4ee8a36` (adds `cfd_solver::positivity`, `cfd_output::residual`) | 20.1 | bit-identical to run 2 |
| 4 | `origin/main` `3d62e40` (adds `cfd_output::movie`, `bench_billig_standoff`, `bench_sedov_blast`, `bench_oblique_shock`, and makes `field_amr` a non-optional dependency) | 20.1 | bit-identical to run 3 |
| 5 | `origin/main` `d642334` (adds a whole new crate, `crates/cfd_steady`, plus `bench_riemann_suite` and `bench_local_time_stepping`) | 19.2 | bit-identical to run 4 |
| 6 | `origin/main` `3e393b6` (adds `bench_stokes_first`'s noise-floor re-gate and its `x86_64` cross-check harness) | 17.1 | bit-identical to run 5 |
| 7 | `origin/main` `10ed87a` — stale since run 9; this row carried the "records committed here" marker when run 7 was the tip. The only base change that **touches `crates/cfd_solver`**: it deletes `SolverConfig::muscl`, adds `deny_unknown_fields` and an opt-in `time_target` module, and rewrites loops into iterator form | 20.1 | bit-identical to run 6 (240 scalar fields + 15 `ke_history` series, by `rerun_compare.py`) |
| 8 | `origin/main` `9d2bc18` (adds `bench_amr_interface_order`; the entire `crates/` delta is a 13-line doc comment) | 23.4 for 14 of 15 | **INCOMPLETE — not a reproduction.** 14 of 15 shards landed, across two dispatches, and are bit-identical to run 7's same 14 (224 scalar fields + 14 `ke_history` series); `gated, M = 0.01, N = 64` never got a Mac slot in ~55 min of trying, so `sweep.py` refused the fit and no verdict is claimed |
| 9 | `origin/main` `b502219`. Adds `crates/cfd_riemann/src/ausm.rs` (AUSM⁺-up, Liou 2006) with `FluxPlugin::ausm_plus_up` / `MusclPlugin::ausm_plus_up`, and a convergence module in `cfd_diag`: the only base whose delta adds a **flux scheme** to the crate this benchmark's flux comes from | 20.7 | bit-identical to run 7 (240 scalar fields + 15 `ke_history` series, by `rerun_compare.py`); 15 of 15 shards, one dispatch, split 8/7 across both minis |
| 10 | `origin/main` `8b1269a`. Its `dev_field_efvm` delta is 3 files (root `README.md`, `Cargo.toml`, `Cargo.lock`) and no `crates/` change at all, but the lock move carries the **FIELD pin** `8732e02` → `2d9e56c8`, which is **+6,268 / −204 lines across FIELD's own `crates/*/src/`** — including `field_core/src/uniform.rs` (+2,281), the structured mesh this case runs on, and `field_core/src/halo.rs` (+727), its periodic halo exchange. The first base change in this series that is **not** additive and **not** confined to `dev_field_efvm` | 20.3 | bit-identical to run 9 (240 scalar fields + 15 `ke_history` series, by `rerun_compare.py`); 15 of 15 shards, one dispatch, split 9/6 across both minis |
| 11 | `origin/main` `c9736b6` — **the base this branch ships on, and the records committed here**. Its `crates/` delta is **+242 / −41** over 7 files, and unlike bases 3-6, 9 and 10 the deletions are concentrated in one place this benchmark compiles against: `crates/cfd_boundary/src/lib.rs`, **+187 / −41**, which unblocks periodic MPI. This case has no boundary condition at all (see [_Why there is no BC_](#why-there-is-no-boundary-condition-anywhere-in-this-measurement)) and runs on one rank, so it cannot reach the new path — argued, then measured anyway | 25.1 | bit-identical to run 10 (240 scalar fields + 15 `ke_history` series, by `rerun_compare.py`); 15 of 15 shards, one dispatch, **all on mini-2** |

### The sixth base change was predicted not to move anything, and then measured anyway

`main` moved once more after run 5, to `3e393b6`. Two things said in advance that
nothing could move, and both were checked before the sweep was dispatched:

- `git diff --stat d642334 3e393b6 -- crates/ Cargo.toml Cargo.lock` is **empty**.
  The newer commits touch `examples/bench_stokes_first/` and docs only.
- After merging `3e393b6`, `cargo build --release -p dev_field_efvm --bin
  bench_low_mach` compiled **nothing** on either mini — `Finished` in 0.24 s and
  0.06 s, zero crates rebuilt. Cargo's fingerprint check compares every source
  input of every crate in the dependency graph, so a no-op means the binary on
  disk is the same binary that produced run 5's records.

**That prediction was then tested rather than relied on, and it held:** run 6 is
the full 15-shard sweep on the merged base, and all **240 non-volatile fields
match run 5 exactly** across the 15 records, with `plots/asymptotic.png`
byte-identical and `q`, `s` and the worst `L2` error unchanged to every printed
digit. The argument from the no-op build is kept above because it is the reason
the re-run was *expected* to agree — but it is not what the entry rests on.

**A first attempt at run 6 was launched and then killed, which is worth saying
because it is the sort of thing that otherwise disappears.** Both minis went to
4/4 saturation from other fleet jobs, and `sweep.py`'s documented contract is to
wait `--mac-wait` seconds (default 900) for a slot and then fall back to running
the shard **locally**. On elizabeth-hpc that would have put release CFD runs in
the foreground of a shared box — against this fleet's standing rule — and would
also have silently mixed `x86_64-linux` records into an `aarch64` sweep. It was
killed before the fallback fired and the committed records were restored from
git. One shard (`gated-m0.003-n64`) had completed on a Mac before the kill; its
record was discarded with the rest rather than kept, because a sweep assembled
from two different dispatches is not one measurement. Nothing was left running on
either mini. The successful run 6 was then dispatched with
`--no-fallback-local --mac-wait 1500`, so the fallback could not fire at all:
**if a shard cannot get a Mac slot the sweep fails instead of quietly changing
architecture.** That is the invocation to use.

Run 2 is the one that mattered most: it was forced by two landed changes that
**do** touch the time-step estimate (`cfl_system` / `cfl_generic_system` now
share one formula, see
[bench_cfl_consistency](../bench_cfl_consistency/README.md), plus a conservative
viscous energy flux), so the committed numbers genuinely could not be assumed to
survive it. Runs 3 and 4 picked up only **opt-in** plugin modules that no
schedule in this benchmark installs, plus other benchmarks' example files; there
`git diff --stat <old> <new> -- crates/` was checked first and showed the solver
untouched, so no movement was expected — and the expectation was then measured
instead of asserted, which is the only reason it is reportable.

**Run 7 is the one to read, because its records are the ones committed here, and
because its base is the only one that touches the solver.** All 15 came back
bit-identical in physics to run 6's (and run 6's to run 5's, run 5's to run 4's):
**240 scalar fields compared key by key across the 15 files** — every one of `mach`, `n`, `t_final`,
`t_reached`, `steps`, `dp_rel`, `dp_rel_initial`, `vel_l2_err`, `ke_ratio`,
`umax_ratio`, `rho_min`, `rho_max`, `truncated`, `case`, `group`, `arch` — **plus
all 15 full `ke_history` series**, with **zero mismatches**. The only field that
moved at all was `wall_s`; `host` is identical too this time, because runs 6 and
7 both ran entirely on mini-2.

That comparison is [`rerun_compare.py`](rerun_compare.py), committed here as of
run 7 rather than described. It asserts first that the two sets have the same 15
keys and that each pair has the same key set, so a field *added* by a base change
fails the comparison instead of being skipped; it refuses outright to compare
two sets on different `arch` values, because across targets exact equality is
the wrong test (that is [`x86_compare.py`](x86_compare.py)'s job); and it
excludes exactly two fields, `wall_s` and `host`, each with its reason in the
docstring. Runs 1-6 made this claim from a script that was not kept. It is kept
now.

`plots/asymptotic.png` regenerated **byte-identically** (MD5
`c148c5f7d59975ea1631241fa9688b2c`) in every re-run, as did `results/gate.log`
(MD5 `6f3093ce6ffd3ce8d0dc7d6ad3d10b3f`, which is why it is safe for
`examples/VALIDATION.md` to be generated from it), and `sweep.py --merge-only`
re-derives `q = 2.0169`, `s = +0.0112` and worst `L2 = 1.3688e-2` from the
committed records alone, without the Macs and without the binary's own gate. The
benchmark is inviscid on a uniform structured mesh, so none of the landed changes
has a path into it; that is now measured **eight** times rather than argued, and
bases 7 and 9 are the two where "no path into it" was not already obvious from
`git diff --stat -- crates/` — base 7 edits `crates/cfd_solver`, base 9 adds a
whole new flux scheme to `crates/cfd_riemann`.

**Core-minutes are not a stable quantity here and should not be read as one.**
19.4 / 18.3 / 20.1 / 20.1 / 19.2 / 17.1 / 20.1 / 20.7 across the eight
reproductions is contention on the Macs, nothing else — runs 3-5 were each
dispatched while most or all of the eight Mac slots were held by other fleet jobs,
run 6 had a quieter mini-2 to itself, which is the whole of why it is the fastest,
run 7 had all four of its concurrent shards on that same single mini because
mini-1 was down, and run 9 — the dearest of the eight — ran two shards at a time
against two other agents' jobs. The range is **17.1-20.7 core-minutes over eight
runs of arithmetically identical work**, i.e. the dearest run costs 21 % more than
the cheapest; quoting any one of them as "the cost" would be quoting the queue.
(An earlier draft of this paragraph summarised the same spread as "±8 %", which
was a summary statistic of seven numbers and is not reproducible from eight, so
the range and the ratio are quoted instead.) The step
count is the stable cost measure: **128,811 RK3 steps**, identical in every run. (Run 8's
14 completed shards read 23.4 core-minutes against 19.7 for the same 14 in run 7
— the widest gap yet, measured while mini-2 was carrying four other agents' jobs
and mini-1 was down. It is not in the eight-run list above because run 8 is not a
reproduction; it is quoted here because it is the same contention effect, larger.)

### A cost figure that was wrong, and is corrected here

Run 2's write-up stated, in `README.md`, `validation/manifest.toml` and
`validation/run.sh`, that **"1038 s"** of the sweep was spent in the two lowest
Mach numbers at `N = 128`. That number is not supported by the records it was
committed alongside: summing `wall_s` over those two runs in run 2's
`results/*.jsonl` gives **884 s**, against a 1098 s total. It is corrected to the
directly measured figure from the committed run — **985.8 s of 1204.2 s, i.e.
81.9 % of the whole sweep in two of its fifteen runs (run 7; it read 808.0 s of
1023.2 s = 79.0 % in run 6)** — which is the real point
the number was there to make, and which the `1/M` step-count scaling predicts.
The erroneous figure is recorded here rather than quietly replaced. (Being a wall
clock, it moves with contention like the core-minute total: 884 s / 949 s / 979 s
/ 894.6 s / 808.0 s / 985.8 s / 1005.1 s over runs 2-7 and 9, i.e. 77.8-81.9 % of
the sweep every time. The fraction, **~80 %**, is the stable part of the claim, and
that is the form it should be quoted in. The committed run 9 reads **1005.1 s of
1244.0 s = 80.8 %**, in the two runs `M = 0.003, N = 128` at 773.5 s / 50981 steps
and `M = 0.01, N = 128` at 231.6 s / 15331 steps — the same two runs, the same
step counts, 2.3 points lower than run 7's share of a slightly dearer sweep.)

### A claim that was wrong, and is corrected on the record

The first draft of this work exempted the gate from `validation/run.sh` and
wrote, in both `validation/manifest.toml` and `run.sh`, that the reason was that
*"its declared and reproduced result is a FAIL ... this gate is red by design
until a low-Mach-corrected flux or preconditioning lands."*

**That sentence was never true of the measurement.** It was written from this
benchmark's own pre-run prediction — the same prediction recorded above as not
borne out — and it survived into the registry prose after the sweep returned a
PASS. A reader of `run.sh` would have come away believing this repo had measured
the Guillard & Viozat `O(M)` pressure mode on this solver. It has not.

The exemption itself is kept, because it has a real and separate basis, now
stated: the binary deliberately **refuses to gate a subset** (a
`--group`/`--mach`/`--n` filter prints `PARTIAL` and returns with no verdict, so
an incomplete sweep cannot acquire one), so the self-gating invocation is the
whole 15-run declared set — a measured ~19-20 core-minutes, ~80 % of it in the
two lowest Mach numbers at `N = 128` alone — against ~8 min for the heaviest
gate `run.sh` currently carries. It also writes its records into the committed
`results/` tree. So it is exempt on **cost**, not on a verdict, and
`bench_carbuncle` and this benchmark are now exempt for explicitly different
reasons rather than one borrowed one.
