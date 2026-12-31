# `bench_ausm_entropy_fix` — AUSM⁺-up's interface speed of sound, from Liou's §2.3

> **This benchmark exists to fix a measured cause, not a band.** The committed
> AUSM⁺-up arm in [`bench_ausm_plus_up`](../bench_ausm_plus_up/README.md)
> records Quirk's odd–even duct FAILing at `Dmax = 2.450994e-01` against a band
> of `1e-2`. That run used `a_½ = ½(a_L + a_R)`. Liou 2006 Eq. (69) permits that
> average, but his §2.3 is where the interface speed of sound is actually
> decided, and the form his Figs. 5/6 identify as entropy-satisfying is
> **Eq. (30)**, not the mean. This directory implements Eq. (28) and Eq. (30),
> puts them behind a config flag with the mean as the default, and gates them on
> three arms whose bands were fixed in the driver sources and committed to git
> **before the first production run** — the commit
> *"bench_ausm_entropy_fix: drivers and PASS BANDS, declared before the first
> run"* (`04e3e00` on this branch), which introduces `BAND_ERR_MAX = 1e-10`,
> `BAND_JUMP_MAX = 0.25` and `BAND_L1_RHO = 0.05` and contains no results.
> (Cited by subject as well as hash because a rebase renumbers the hash;
> `git log --format='%h %s' main..HEAD` locates it either way.)
>
> The band of `1e-2` on `Dmax` is `bench_carbuncle`'s and was not touched.
> **If the duct still FAILs, the FAIL is recorded.** It is.

Evidence tier: **analytical** on all three arms.

* arm 1 — an exact steady solution of the Euler equations (a stationary normal
  shock, derived here from the Rankine–Hugoniot conditions, with the three jump
  conditions and the Prandtl relation asserted on the derived states at
  run time);
* arm 2 — the exact solution of a Riemann problem, computed by an independent
  Newton/self-similar-sampling solver that shares no flux, EOS-evaluation or
  time-integration path with the solver under test;
* arm 3 — Quirk's odd–even duct, inherited verbatim (analytical shock states +
  qualitative structure), with `bench_carbuncle`'s own diagnostic and band.

---

## 1. The primary source, and exactly what it says

> M.-S. Liou, *A sequel to AUSM, Part II: AUSM⁺-up for all speeds*,
> **J. Comput. Phys. 214**(1):137–170 (2006), `doi:10.1016/j.jcp.2005.09.020`.

Read from the publisher PDF in the fleet's literature drop (per
[`REVIEW_2026-12-05.md`](../../../.openclaw/workspace/coordinator/artifacts/cfd_literature/REVIEW_2026-12-05.md),
read first; its `benchmarks.csv` was **not** used as a source for any number
here):

```text
cfd_literature/nas_pdfs/[Journal of Computational Physics 2006-may vol. 214 iss. 1] A sequel to AUSM, Part II_ AUSM+-up for all speeds{LIOU, MENG-SING}(2006)[10.1016_j.jcp.2005.09.020] libgen.li.pdf
cfd_literature/nas_txt/liou2006_jcp214_ausm_plus_up.txt
```

**§3.3, "Algorithm: AUSM⁺-up for all speeds", Eq. (69)** — the licence the
committed code was using:

> First, one defines, `M_{L/R} = u_{L/R}/a_½`, (69) where `a_½` is defined
> either by Eq. (30) or a simple average of `a_L` and `a_R`.

**§2.3, "Choice of interface speed of sound `a_½`"** — where the choice is
argued. §2.3.1, "Shock resolution":

> Similar to the AUSM⁺ scheme [16], it is also possible for the basic scheme to
> find an interface speed of sound `a_½` such that a normal shock can be exactly
> resolved between two discontinuous states, even when both `M_p` and `p_u` are
> included. Interestingly, the same formula is valid here as well, i.e.
>
>     a_½ = min(â_L, â_R),  where  â = a*²/max(a*, |u|).          (28)
>
> Here, `a*` is the critical speed of sound evaluated when the local Mach number
> is unity. In the case of perfect gas, this can be expressed in terms of total
> enthalpy,
>
>     a*² = [2(γ − 1)/(γ + 1)] H_t.                               (29)
>
> The result displayed in Fig. 4 demonstrates that a stationary shock is exactly
> preserved.

§2.3.2, "Entropy-satisfying property":

> Because of this exactness property of resolving a shock, no distinction
> between a (compression) shock or an entropy-violating expansion shock can be
> made, as displayed in Fig. 5, where both the speed of sound given in Eq. (28)
> and the Roe flux splitting yield an expansion shock, instead of the
> entropy-satisfying exact solution shown with the solid line.
>
> Interestingly, a slight modification of Eq. (28) will just cure the problem by
> simply incorporating the information of flow direction, which can be readily
> accomplished by inserting a "−" sign in `u_R`,
>
>     â_L = a*²/max(a*, u_L),   â_R = a*²/max(a*, −u_R).          (30)
>
> The initial entropy-violating jump states now turn into a smooth expanding
> flow, as seen in Fig. 6.

Figure captions, verbatim:

> Fig. 4. Exact shock capturing.
> Fig. 5. Inverse shock problem showing violation of the entropy condition.
> Left: Eq. (28); Right: Roe splitting.
> Fig. 6. Inverse shock problem showing the entropy-satisfying property.
> Left: Eq. (30); Right: Godunov method.

So: **Eq. (30) is the entropy-fix numerical sound speed**, Eq. (28) is the
exact-shock one that Fig. 5 shows failing the entropy condition, and the
arithmetic mean of Eq. (69) is a third thing about which §2.3 claims nothing.
Both of Liou's figures were produced at `CFL = 1.00, N = 100` (printed in the
figure panels), on `x ∈ [−1, 1]` with a density axis from `0.0` to `1.0`.

### The TM-106524 cross-check — **completed**

The goal asks for the derivation to be cross-checked against Liou, **NASA
TM-106524** (*A Continuing Search for a Near-Perfect Numerical Flux Scheme,
Part I: AUSM⁺*, NASA Lewis, March 1994) §2.3's exact stationary-shock numerical
sound speed. TM-106524 is **not** in the 2026-12-05 NAS drop (`grep -ril 106524
nas_txt/` matches only Liou 2006's reference [16]), so it was retrieved from
**NTRS**, NASA's own repository and a primary source for a NASA TM:

```text
https://ntrs.nasa.gov/citations/19940020698
sha256 e287f6b896b01d786e178f5818dadb92e34da5c76d7eed9e19f0e3752dac77a1  (48 pp, 1957838 B)
```

Full quotations, the reading of each lossy OCR passage, and the algebra are in
**[`TM-106524-CROSSCHECK.md`](TM-106524-CROSSCHECK.md)**. The result, in brief:

* **§2.3 "Definition of `a_{j+1/2}`", Lemma 2.6, Eq. (25)**: with `a*` the
  critical sound speed at the upstream state, `a_{j+1/2} = a*²/u_j` "exactly
  captures the shock without any intermediate states". The proof's own
  intermediate result is `a_{1/2} = u_R = u_i`, and it closes on the **Prandtl
  relation** `u_R u_L = a*²= [2/(γ+1)] a_t²` with `a_t² = (γ−1)h_t` — i.e.
  `a*² = [2(γ−1)/(γ+1)] h_t`, **Liou 2006 Eq. (29) exactly**.
* **Eq. (27)** generalises Eq. (25) to all speed regimes as
  `a_{j+1/2} = min(â_L, â_R)`, `â = a*·min(1, a*/|u|)`, with "`â` is taken to be
  `a*` when `|u| < a*`". That is **identical to Liou 2006 Eq. (28)**, since
  `a*·min(1, a*/|u|) = min(a*, a*²/|u|) = a*²/max(a*, |u|)`.

So Liou 2006 §2.3.1's "*the same formula is valid here as well*" is confirmed
against the report itself rather than taken on his word, and the identity is
asserted — not just described — by
`eq28_matches_tm106524_eq25_on_the_stationary_shock` over
`M₁ ∈ {1.5, 2, 3, 6, 12}`.

**Two things the 1994 report adds**, both corroborating results arms 1 and 2 had
already measured independently:

1. It **names the arithmetic mean** as one of three alternatives usable "for
   simplicity, but at the expense of losing the above exact property". Losing
   exactness is exactly what arm 1 measures for the mean (`err_max`
   `2.372992e-01` against `2.368476e-16`), and the report says it first. The same
   remark hedges that "no other adverse effects have been discovered thus far in
   our tests" — arm 3 is a case where an adverse effect *is* found, which is not
   a contradiction (the duct is not among its tests) but is a counterexample to
   the hedge.
2. It states the **entropy-violation premise in 1994**: "Due to the above exact
   property, the AUSM⁺, like the Roe splitting, also can not distinguish whether
   the discontinuity is a shock or an expansion", with the caveat that it needs
   the initial condition to be *exactly* the expansion-jump condition — which is
   what arm 2 sets on purpose. TM-106524 has **no Eq. (30)**; the flow-direction
   sign flip is genuinely new in the 2006 paper.

What the cross-check does **not** settle: TM-106524 predates `M_p`/`p_u`
entirely, so "the formula survives their addition" rests on Liou 2006 plus arm
1; and the report is 1-D throughout, so it does not resolve the `H_t` vs `H_n`
reading below (though its Prandtl-relation proof supports the normal-frame
choice, the relation being a statement about normal components).

### Two things Eq. (29) does not say, and the choices made

Both are documented in the flux source and both are *measured*, not asserted.

* **`γ`.** This repo's `Eos` trait exposes `pressure` and `sound_speed`, not
  `γ`. Eq. (29) is recovered through `γ = ρa²/p`, exact for the calorically
  perfect gas Eq. (29) is derived for ("In the case of perfect gas…"). Pinned by
  `gamma_is_recovered_from_the_state`.
* **`H_t` under direction splitting.** §2.3 is 1-D. In a direction-split
  multi-D flux, `H_t` could mean the full `(ρE + p)/ρ = h + |v|²/2` or the
  normal-frame `H_n = h + u_n²/2`. **`H_n` is used**, because Eq. (28)'s
  exactness rests on the Prandtl relation, which is a statement about normal
  components only; with the full `H_t` and `u_t ≠ 0`, `a*` is inflated by
  `u_t²/2` and the exactness is lost. `eq28_exact_shock_survives_a_tangential_velocity`
  asserts exactness at `u_t = 0.7 a_L` under `H_n` and asserts that the two
  readings genuinely differ there. The two coincide at `u_t = 0`, which covers
  every figure in Liou's §2.3. **This is an interpretation, not a statement in
  the paper**, and it matters for arm 3, where the duct flow does carry a
  tangential component.

## 2. What is in this directory

| file | what it is |
|---|---|
| `shock_1d.rs` | arms 1 and 2: `--case stationary` and `--case inverse`, `--sound-speed mean\|eq28\|eq30`. Contains the Rankine–Hugoniot derivation, its run-time assertion, and the independent exact Riemann solver |
| `quirk_duct_replicate.rs` | arm 3: a **replicate** of `examples/bench_carbuncle/quirk_duct.rs` (owned by a concurrent goal, not edited), differing only by a `--sound-speed` option and an `ausm` default for `--flux` |
| `sweep.py` | `--plan / --build / --run / --plot`; one process and one JSON per case, two slots × two Macs, local qsub fallback |
| `out/json/*.json` | one record per case, written by the case itself — the committed evidence. These are the **aarch64-macos** (Mac) records |
| `out/json-linux-x86_64/*.json` | the same 22 cases from the earlier **x86_64-linux** run, kept so the cross-architecture claim is re-checkable from committed files alone |
| `xarch.py` → `out/xarch.md` | diffs those two trees: every gated metric and every verdict, both architectures side by side. Reads committed JSON only — no solver, no Mac, no network |
| `out/csv/*.csv` | arms 1 and 2 profiles, numerical **and exact**, per case |
| `out/log/*` | per-case stdout, the two Mac release-build logs (`build_mini-*.log`, rc=0), and the earlier run's `mac-run` build attempts |
| `plots/*.png` | regenerated by `sweep.py --plot` from `out/json` + `out/csv` alone |
| `TM-106524-CROSSCHECK.md` | the completed TM-106524 §2.3 cross-check: provenance, SHA-256, every quotation as-extracted plus its reading, and the Eq. (25)/(27) ↔ Eq. (28)/(29) algebra |
| `bench.toml` | registry fragment `tools/registry.py` reads to generate this bench's row in [`../VALIDATION.md`](../VALIDATION.md) |

The flux change is in
[`crates/cfd_riemann/src/ausm.rs`](../../crates/cfd_riemann/src/ausm.rs)
(`InterfaceSoundSpeed`, `critical_sound_speed`, and eight new unit tests) and
[`crates/cfd_solver/src/lib.rs`](../../crates/cfd_solver/src/lib.rs)
(`FluxPlugin::ausm_plus_up_with`).

### Reproducibility of everything already committed

`InterfaceSoundSpeed::ArithmeticMean` is `Default`, `AusmPlusUp::with_cutoff_mach`
keeps its signature and its old behaviour, and `FluxPlugin::ausm_plus_up(m_co)`
is unchanged. So `bench_ausm_plus_up`, `bench_carbuncle`,
`sod_exact_convergence` and every other existing consumer get byte-identical
fluxes. Two checks, not one:

* `default_sound_speed_is_the_arithmetic_mean` asserts the default flux is
  bit-identical to the explicitly-mean flux, in all three directions;
* arm 3 runs the **unmodified** `bench_carbuncle_quirk --flux ausm` binary and
  requires its `Dmax` to equal this branch's `quirk_mean` to all printed digits.

## 3. The three arms and their bands

Bands are in the driver sources as `const`s, were committed before the first
production run, and are not to be moved.

### Arm 1 — a stationary normal shock, captured exactly

Pre/post states derived from Rankine–Hugoniot (the derivation is in
`shock_1d.rs`'s module docs and its residual is asserted below `1e-13` at
start-up). Normalised Liou-style: `γ = 1.4`, upstream `a₁ = 1`, densities scaled
so the post-shock density is exactly 1 — which is the `0 … 1` density axis of
Figs. 5/6.

```text
pre  (supersonic): rho 0.375  u 2.00  p 0.267857143  a 1.000000  M 2.0000
post (subsonic)  : rho 1.000  u 0.75  p 1.205357143  a 1.299038  M 0.5774
```

The jump is placed exactly on a cell face, so the exact solution is *steady* and
any motion is numerical. Supersonic inflow upstream, zero-gradient downstream,
slip walls transversely (which makes the run exactly 1-D). Fixed `dt` from the
initial data at 1-D CFL 0.5, 2000 steps, `N ∈ {40, 100, 200}`.

```text
PASS iff  err_max <= 1e-10  AND  front_shift == 0 cells
err_max = max over interior cells, over {rho, u, p}, of |numerical - exact|
          scaled by that variable's range across the shock
```

`1e-10` is four orders above the f64 round-off random walk over 2000 steps × 3
RK stages (`~eps·sqrt(6000) ~ 1e-14`) and eight orders below the `O(1e-2)` error
a non-exact `a_½` gives. It cannot be passed by luck.

### Arm 2 — Liou's inverse-shock / expansion-shock problem

The **same two states, swapped**: subsonic on the left, supersonic on the right.
That jump satisfies Rankine–Hugoniot and violates the entropy condition. Liou's
grid: `x ∈ [−1, 1]`, `N = 100`; refined here to `N ∈ {100, 200, 400}`,
`t_end = 0.4`, 1-D CFL 0.5 (this repo's SSP-RK3 on a Cartesian mesh, not Liou's
integrator, so his `CFL = 1.00` is not transferable).

The exact entropy-satisfying solution of that Riemann problem, from the
independent solver: a **left rarefaction** (head `x/t = −0.5490`, tail
`+0.9544`), a **contact** at `u* = 2.00286`, and a very weak **right shock** at
`3.00172` (`p*/p_R = 1.004`). Star state `p* = 0.268932`, `ρ*_L = 0.342501`,
`ρ*_R = 0.376074`.

```text
PASS iff  jump_max <= 0.25  AND  l1_rho <= 0.05
jump_max = max over adjacent interior cell pairs of |d rho| / (rho_L - rho_R)
l1_rho   = volume-weighted L1 density error vs the exact Riemann solution,
           in units of rho_L = 1
```

`jump_max` is the structural question — *is the expansion shock still there?* If
it survives it is a one-cell jump of the full amplitude and `jump_max = 1`; the
exact solution at `N = 100` spreads the drop over ~30 cells plus a 0.054-amplitude
contact, so a correct solution sits near 0.1. `0.25` is the log-midpoint.

### Arm 3 — a replicate of the Quirk duct arm, same resolution and CFL

`800 × 20` unit cells, `Ms = 6`, centre-line `±1e-6`, fixed `dt` at CFL 0.5,
2000 steps — identical to the committed `bench_ausm_plus_up` arm (B) row. Band
`Dmax <= 1e-2`, `bench_carbuncle`'s, **unchanged**. Four cases: the three `a_½`
variants through the replicate, plus the unmodified `bench_carbuncle_quirk`
binary as the old-vs-new reference.

<!-- RESULTS:BEGIN -->
## 4. Results

Run twice, on two architectures, 22 cases each time. Every number below is read
out of `out/json/*.json`, and **every gated number is bit-identical between the
two runs** (§4.7).

* **`out/json/` — the Mac sweep, 2026-12-05**, `aarch64-apple-darwin`, release,
  dispatched by `sweep.py --run` across **macos-arm64-a and macos-arm64-b**, two slots per
  host. Release builds returned rc=0 on both (`out/log/build_macos-arm64-a.log`,
  `out/log/build_macos-arm64-b.log`, 8.2 s and 8.9 s). All 22 cases completed with
  `stop_reason = steps_complete` and their full step budget, 0 nonzero exits;
  longest case 27.9 s. This is the sweep the mac-fleet rule asks for.
* **`out/json-linux-x86_64/` — the earlier run**, `x86_64-unknown-linux-gnu` on
  **linux-x86_64** through the `qsub` build queue, 4 workers, whole sweep
  3 m 51 s, longest case 230 s. It was made when both Macs were genuinely
  unavailable — `macos-arm64-a` `BAD` (`cargo -V failed/hung`, the known
  wedged-launcher mode) and `macos-arm64-b` at 4/4 slots held by other fleet agents
  through two attempts, `--wait 300` (exited **75**) and `--wait 1500`. Those
  two attempt logs are still committed (`out/log/mac-run-build-attempt.log`,
  `out/log/mac-run-build-2.log`) because that fallback is part of this
  benchmark's history; they are **not** the current state.

The duct is ~8.2× faster on an M6 than on linux-x86_64 (27.9 s against
229.5 s). That is two different machines, not a benchmark result, and no
verdict here is a timing.

### 4.1 Headline

**Liou's Eq. (30) is the right `a_½`, and it does not fix Quirk's duct.** Arms 1
and 2 reproduce Liou's Figs. 4, 5 and 6 exactly, including the failure Fig. 5 is
*about*. Arm 3 then measures the duct with the corrected sound speed and finds
`Dmax` **worse**, not better: `3.492672e-01` against the arithmetic mean's
`2.450994e-01`, a factor of 1.43, against a band of `1e-2` that was not touched.

So the measured cause of the duct FAIL is **not** the arithmetic-mean interface
sound speed. The hypothesis in this goal's title is falsified by its own gate,
and the FAIL is recorded with the evidence.

### 4.2 Arm 1 — stationary normal shock (Liou Fig. 4)

Rankine–Hugoniot residual on the derived states: **`1.480e-16`** (hard error
above `1e-13`), so the three jump conditions and `u₁u₂ = a*²` hold to round-off
on the states the arm is run with.

`a_½` at the shock interface, and the flux error against the exact
Rankine–Hugoniot flux — the side-by-side the goal asks for, printed by every
case:

| `a_½` form | `a_½` | max rel. flux error vs exact R–H flux |
|---|---|---|
| mean, Eq. (69) | `1.149519052838e+00` | `4.105379e-02` |
| Eq. (28) | `7.500000000000e-01` | `0` |
| Eq. (30) | `7.500000000000e-01` | `0` |

`7.5e-01` is the post-shock velocity `u₂` **exactly** — the prediction of the
re-derivation in §1 (`â_L = a*²/u_L = u₂` by Prandtl, `â_R = a*`, `a_½ = min`),
which also forces `M_R = 1` and hence `M⁻_(4) = P⁻_(5) = M_p = p_u = 0`. The
sign flip of Eq. (30) is inert here because the downstream state is subsonic,
which is why the two forms agree to the last printed digit.

| `a_½` | N = 40 | N = 100 | N = 200 | band | verdict |
|---|---|---|---|---|---|
| Eq. (28) | `2.368476e-16` | `2.368476e-16` | `2.368476e-16` | `1e-10` | **PASS** |
| Eq. (30) | `2.368476e-16` | `2.368476e-16` | `2.368476e-16` | `1e-10` | **PASS** |
| mean | `2.372992e-01` | `2.373009e-01` | `2.372912e-01` | `1e-10` | **FAIL** |

`front_shift = 0` cells in every case. The error is **resolution-independent**
for all three forms, which is the signature of a pointwise flux property rather
than a truncation error — the mean's `2.37e-1` is the steady state the
not-quite-R–H interface flux relaxes to, not something refinement can remove.
Fourteen orders of magnitude separate the passing from the failing rows, so no
verdict here depends on where in that gap the band sits.

### 4.3 Arm 2 — Liou's inverse-shock problem (Figs. 5 and 6)

`a_½` at the reversed (entropy-violating) jump, which is where the three forms
part company:

| `a_½` form | `a_½` | reproduces the forbidden jump's own flux? |
|---|---|---|
| mean, Eq. (69) | `1.149519052838e+00` | no (rel. err `1.094768e-01`) |
| Eq. (28) | `7.500000000000e-01` = `u_L` | **yes, exactly** (`0`) |
| Eq. (30) | `1.224744871392e+00` = `a*` | no (rel. err `1.410774e-01`) |

That is §2.3.2 in two rows: Eq. (28) picks `a_½ = u_L`, which puts `M_L = 1` and
reproduces the Rankine–Hugoniot flux of a discontinuity the entropy condition
forbids, so the expansion shock is a steady discrete solution; Eq. (30)'s sign
change replaces `u_L` with `a* = √1.5`, and it is not.

| `a_½` | metric | N = 100 | N = 200 | N = 400 | band | verdict |
|---|---|---|---|---|---|---|
| Eq. (28) | `jump_max` | `1.000000e+00` | `1.000000e+00` | `1.000000e+00` | `0.25` | **FAIL** |
| Eq. (28) | `l1_rho` | `4.9484e-02` | `4.9484e-02` | `4.9490e-02` | `0.05` | pass (see below) |
| Eq. (30) | `jump_max` | `1.6699e-01` | `9.3739e-02` | `4.9367e-02` | `0.25` | **PASS** |
| Eq. (30) | `l1_rho` | `1.0660e-02` | `7.1543e-03` | `4.6216e-03` | `0.05` | **PASS** |
| mean | `jump_max` | `1.7490e-01` | `9.9857e-02` | `5.4405e-02` | `0.25` | **PASS** |
| mean | `l1_rho` | `1.1032e-02` | `7.4460e-03` | `4.8451e-03` | `0.05` | **PASS** |

**Eq. (28)'s `jump_max` is exactly `1.000000e+00` at every resolution** — the
initial one-cell discontinuity has not moved or smeared by a single cell in
2000-odd steps on three different grids. That is Liou's Fig. 5, left panel,
reproduced as a number. Eq. (30) is Fig. 6, left panel: the jump has become a
fan whose steepest adjacent-cell step falls like `1/N` (`0.167 → 0.094 →
0.049`, ratios `0.561 / 0.527`), i.e. the structure is a resolved expansion, not
a shock.

Eq. (30) is also **uniformly more accurate than the mean** on this problem, by
3.4 % / 3.9 % / 4.6 % of `l1_rho` at the three resolutions, with the same
fitted convergence (`l1_rho` ratios `0.671 / 0.646` against the mean's
`0.675 / 0.651`). Small, but one-signed across the ladder.

**An honest weakness in arm 2's own band**, recorded rather than fixed: the
`l1_rho <= 0.05` leg of the gate is nearly uninformative here. Eq. (28)'s
preserved expansion shock scores `4.948e-02` — *inside* the 0.05 band — because
the forbidden jump happens to sit where the exact fan is, so an L1 norm barely
notices that the solution is structurally wrong. The arm catches it only through
`jump_max`, which was declared alongside it precisely because a norm cannot ask
a structural question. The band is **not** tightened after the fact; what is
recorded is that it would not have caught this on its own.

### 4.4 Arm 3 — Quirk's odd–even duct, old `Dmax` against new

`800 × 20` unit cells, `Ms = 6`, `ε = ±1e-6`, fixed `dt` at CFL 0.5, 2000 steps.
Band `1e-2` — `bench_carbuncle`'s, **unchanged**.

| case | binary | `a_½` | `Dmax` | band | steps | wall [s] | host | verdict |
|---|---|---|---|---|---|---|---|---|
| `quirk_carbuncle_binary_ausm` | `bench_carbuncle_quirk` (**unmodified**) | mean (its default) | `2.450994013801e-01` | `1e-2` | 2000/2000 | 23.642 | macos-arm64-b | **FAIL** |
| `quirk_mean` | this bench's replicate | mean, Eq. (69) | `2.450994013801e-01` | `1e-2` | 2000/2000 | 21.223 | macos-arm64-a | **FAIL** |
| `quirk_eq28` | replicate | Eq. (28) | `3.492671756586e-01` | `1e-2` | 2000/2000 | 24.224 | macos-arm64-a | **FAIL** |
| `quirk_eq30` | replicate | Eq. (30) | `3.492671762992e-01` | `1e-2` | 2000/2000 | 27.905 | macos-arm64-b | **FAIL** |

Four things this table establishes, in order of how load-bearing they are:

1. **The hypothesis is falsified.** Eq. (30) raises `Dmax` from `2.45e-01` to
   `3.49e-01`, a factor of **1.4253**, and leaves it **34.9×** outside the band.
   Correcting `a_½` to the form Liou's §2.3 argues for does not cure Quirk's
   odd–even decoupling; it makes the measured deviation worse. The band was not
   moved, and the FAIL is the result.
2. **The replicate is faithful and the default path did not move.** The
   unmodified `bench_carbuncle_quirk` binary and this bench's replicate give
   `Dmax = 2.450994013801e-01` — identical in all 13 printed digits, and now
   identical **across two hosts**, since the control ran on `macos-arm64-b` and the
   replicate on `macos-arm64-a` — and that number is the `2.450994e-01` already
   committed in
   [`bench_ausm_plus_up`](../bench_ausm_plus_up/README.md) §(B). So (a) the copy
   in `quirk_duct_replicate.rs` reproduces the arm it replicates, and (b) adding
   `InterfaceSoundSpeed` to `cfd_riemann` left the arithmetic-mean path exactly
   where it was. `bench_carbuncle` and `bench_ausm_plus_up` were not edited and
   do not need re-running.
3. **Eq. (28) and Eq. (30) agree to 1.8e-09 relative on the duct**
   (`3.492671756586e-01` vs `3.492671762992e-01`). That is a prediction of §1's
   algebra, not a coincidence: the duct's wave is a *compression* shock, where
   the sign flip in `â_R` is provably inert (`max(a*, −u_R) = max(a*, u_R) = a*`
   whenever the downstream state is subsonic — the unit test
   `eq30_differs_from_eq28_only_on_the_inverse_shock` asserts bit-for-bit
   equality there). The residual `1.8e-09` is the transient sonic interfaces
   inside the decoupling sawtooth, which is the only place in this problem the
   two forms can differ. **Arm 3 therefore measures Eq. (28)'s exact-shock
   property, not Eq. (30)'s entropy fix** — and it is the exact-shock property
   that makes `Dmax` worse.
4. **Which points at a mechanism, stated as a hypothesis and not gated here.**
   Exactly preserving a stationary discontinuity means the scheme adds *no*
   dissipation to a shock-aligned interface. Quirk's §3 mechanism is a transverse
   density perturbation fed linearly in step count by a pressure perturbation
   inside the shock, and what suppresses it is transverse dissipation at the
   shock (his §3.2 contrast: Rusanov's `ρ̃^{n+1} = (1 − 2ν_y)ρ̃^n` decays).
   Removing the last of the normal-direction interface dissipation — which is
   what "exactly preserved" means — plausibly leaves the odd–even mode slightly
   freer. This benchmark does **not** establish that; it establishes the sign and
   the size of the effect. A FOLLOWUP proposes the measurement that would.

### 4.5 Verdict per arm

| arm | what it gates | verdict |
|---|---|---|
| 1 — stationary normal shock | Eq. (28)/(30) capture it exactly; the mean does not | **PASS** for Eq. (28) and Eq. (30) (3/3 resolutions each); **FAIL**, as expected, for the mean |
| 2 — Liou's inverse shock | the entropy-violating expansion shock must disappear | **PASS** for Eq. (30) and the mean (3/3 each); **FAIL** for Eq. (28) (3/3) — *and that FAIL is the verification*, it is Liou's Fig. 5 |
| 3 — Quirk duct replicate | `Dmax <= 1e-2`, band inherited unchanged | **FAIL** for all four cases. Eq. (30) is 1.43× worse than the mean. No band widened |

All 22 cases have now been reproduced **on a second architecture**, bit for
bit — see §4.7. Earlier, arms 1 and 2 were also re-run end to end after a
clippy fix touched `shock_1d.rs` (`n % 2 == 0` → `n.is_multiple_of(2)` in an
assertion) and all 18 records came back identical in every printed digit.

22 gated records, 10 not PASS. 9 of those 10 are *expected* not-PASSes (the
mean on arm 1, Eq. (28) on arm 2), which is what "MIXED, by design" means; the
tenth group is the four duct FAILs.

### 4.6 Unit tests, and the gates that prove nothing moved

`cargo test --release -p cfd_riemann`: **25 passed, 0 failed** (17 pre-existing,
8 new). Counted, not asserted: `ausm.rs` carries 10 `#[test]` on `origin/main`
and 18 here, `lib.rs` 7 and 7.

`cargo test --release -p cfd_solver --test sod_exact_convergence`: **3 passed,
0 failed** — including `sod_ausm_plus_up_matches_exact_riemann_profile` and its
wrong-γ negative control, which are the committed AUSM⁺-up Sod/Toro gate. They
exercise the default (arithmetic-mean) path through `FluxPlugin::ausm_plus_up`,
so they are the second independent confirmation that adding the flag changed no
committed result.

`cargo clippy --release --all-targets -- -D warnings` is **clean for both crates
this branch changes** (`cfd_riemann`, and `cfd_solver --lib`). It is *not* clean
for the whole workspace, for one pre-existing reason that is not this branch's:
`crates/cfd_solver/src/positivity.rs:344` trips
`clippy::neg_cmp_op_on_partial_ord` on `assert!(!(nan <= 0.0))` — a deliberate
NaN-trap assertion whose `black_box` guard no longer satisfies the lint on
rustc 1.96. That line is byte-identical on this branch's base commit and
`positivity.rs` is not in this branch's diff. FOLLOWUP.

`examples/VALIDATION.md` is **not** regenerated by this branch, and the reason is
recorded rather than worked around: `tools/registry.py check` is already fatal on
`origin/main`, for two causes that are not this branch's and that this branch
does not touch —

```console
$ python3 tools/registry.py check
FATAL: examples/bench_prandtl_meyer/ is a benchmark with no bench.toml registry
fragment, so the index would not know it exists
```

and, behind it, `bench_stokes_first/bench.toml` declaring `text = "70 of 71"`
while its README no longer contains that string (`grep -c "70 of 71"
examples/bench_stokes_first/README.md` → `0`, after that ladder was re-measured
to 27/27). Both were verified pre-existing: `git diff --name-only
origin/main...HEAD -- examples/bench_prandtl_meyer/` is empty, and neither
directory appears in this branch's diff.

This bench's **own** fragment was validated directly, which is the part that
matters here — `registry.py`'s own `row_text()` and `check_skips()`, called on
this fragment alone:

```text
fragments matched: 1
--- RENDERED ROW (gated=True) ---
**MIXED, by design -- and no band was moved** -- ... 22 gated, 10 not PASS.
--- check_skips() ---
problems: NONE
```

So the row renders from the committed JSON, every substituted value resolves,
the derived counts come out `22 gated, 10 not PASS` (matching §4.5), and
`check_skips()` accepts the `9 → 10` `run_by_run_sh = false` count bump in both
`validation/manifest.toml` and `validation/run.sh`. Both pre-existing failures
are FOLLOWUPs.
The pre-existing `split_mach_properties` and `split_pressure_properties`
([M1]–[M6]/[P1]–[P6], Liou TM-106524 Propositions 2.1/2.2) are untouched and
green, as are `mirror_symmetry`, `supersonic_upwinding_is_exact`,
`consistency_uniform_state_is_physical_flux` and
`ausm_alpha_reduces_to_ausm_plus`.

### 4.7 The cross-architecture check

Both record trees are committed, so this is re-derivable with no Mac, no solver
and no network:

```console
$ python3 examples/bench_ausm_entropy_fix/xarch.py | tail -3
numeric metrics compared: 58; bit-identical: 58
verdicts: 22/22 identical
```

The full table is committed as [`out/xarch.md`](out/xarch.md). Every gated
metric of all 22 cases — `err_max`, `jump_max`, `l1_rho`, `Dmax` — is **bit-
identical** between `aarch64-apple-darwin` and `x86_64-unknown-linux-gnu`, and
all 22 verdicts agree. Only `wall_seconds`, `host` and `target` differ.

Two things that follow, and one that does not:

* **No verdict in this benchmark depends on the host or the architecture.** That
  matters most for the two numbers the conclusions rest on: `Dmax` for the mean
  (`2.450994013801e-01`) and for Eq. (30) (`3.492671762992e-01`) are bit-equal
  on both platforms, so the 1.4253 factor that falsifies this goal's hypothesis
  is not a floating-point artefact of one machine.
* **Eq. (28)'s `jump_max = 1.000000e+00` is exactly 1 on both architectures**, at
  all three resolutions. A preserved one-cell discontinuity is the kind of claim
  that could in principle be a lucky round-off; it is not.
* What this does **not** show is independence from the *compiler* — both runs are
  the same rustc version and the same `--release` profile. Bit-identity across
  two instruction sets is strong evidence the arithmetic is not marginal, but it
  is not an optimisation-level sweep.

## 5. Weaknesses, stated plainly

1. ~~The TM-106524 cross-check is incomplete.~~ **Done** — the report was
   retrieved from NTRS and §2.3's Eq. (25)/(27) diffed against Liou 2006
   Eq. (28)/(29) (§1 and
   [`TM-106524-CROSSCHECK.md`](TM-106524-CROSSCHECK.md)); the identity is now a
   unit test. The residual limit is narrower and worth keeping in view: the PDF
   is an old scan whose extracted text is lossy, so each quotation is given **as
   extracted** alongside the reading taken from it, and a reader who wants to
   audit the readings has to open the PDF (URL and SHA-256 are recorded). The
   PDF itself is deliberately **not** committed to this repo.
2. **Arm 2's `l1_rho` band would not have caught Eq. (28) on its own**
   (`4.948e-02` against `0.05`). See §4.3. Not tightened after the fact.
3. **The `H_n` reading of Eq. (29) is an interpretation**, not something the
   paper states, and arm 3 is the one arm where it can matter (the duct carries a
   transverse velocity component). The interpretation is justified by the Prandtl
   relation and measured by `eq28_exact_shock_survives_a_tangential_velocity`,
   but no arm here isolates how much of arm 3's `Dmax` depends on it. A
   `--enthalpy full|normal` sweep would answer that; it is a FOLLOWUP, not
   silently chosen.
4. **`γ = ρa²/p`** is exact for a calorically perfect gas and *only* for one. A
   real-gas EOS would need Eq. (29) rederived, not just this identity replaced.
5. **Arms 1 and 2 are 1-D and inviscid at one shock strength** (`M₁ = 2`,
   `γ = 1.4`). The exactness of Eq. (28)/(30) is asserted over
   `M₁ ∈ {1.5, 2, 3, 6, 12}` in the unit tests but gated at `M₁ = 2` only.
6. **Arm 3 duplicates ~1050 lines** of `bench_carbuncle/quirk_duct.rs`, because
   that file is owned by a concurrent goal. The duplication is measured-faithful
   (§4.4.2) but it is still duplication, and a `PROMOTE:` FOLLOWUP names the fix.
7. **No arm here measures accuracy on a smooth problem.** `bench_ausm_plus_up`
   records AUSM⁺-up converging slightly below first order on its low-Mach
   vortex with the arithmetic mean; whether Eq. (30) moves that is not measured,
   and Eq. (30) is **not** made the default, so nothing downstream changes until
   it is.
8. **Two architectures, one compiler.** This was previously recorded as
   "x86_64/Linux only, no cross-architecture check possible". That gap is now
   **closed**: all 22 cases were re-run on both Macs and every gated metric is
   bit-identical to the Linux run (§4.7), which also makes §4.4.2's 13-digit
   control agreement a cross-host one. What remains untested is the *compiler*
   axis — both runs used the same rustc and the same `--release` profile, so
   nothing here rules out an optimisation-sensitive expression. A
   `-C opt-level` / `--target-cpu` sweep would close that; it is a FOLLOWUP.

## 6. Reusable pieces (promotion candidates, not moved in this PR)

See the `FOLLOWUPS` of this goal's report. In short: the exact Riemann solver and
the Rankine–Hugoniot state builder in `shock_1d.rs` are wanted by at least three
existing benchmarks; `PerturbedDuctMesh` + `RotatedFlux` are now duplicated in
two directories and want to be a crate.
<!-- RESULTS:END -->
