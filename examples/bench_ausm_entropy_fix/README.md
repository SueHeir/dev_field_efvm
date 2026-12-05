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
> **before the first production run** (commit `b8c7ff2`).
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

### The TM-106524 cross-check, and its limit

The goal asks for a cross-check against Liou, NASA TM-106524 §2.3's exact
stationary-shock numerical sound speed. **TM-106524 is not in the 2026-12-05
NAS drop** (`grep -ril 106524 nas_txt/` returns only Liou 2006's own reference
list, entry [16]: "M.-S. Liou, A sequel to AUSM: AUSM⁺, *Journal of
Computational Physics* **129** (1996) 364–382. Also NASA TM 106524, March
1994"), and this agent has no network access to NTRS. So the cross-check is
made *inside* the primary that is in hand, and its limit is stated rather than
papered over:

1. **Liou 2006 §2.3.1 states the identity for us.** "Similar to the AUSM⁺
   scheme [16], it is also possible … *Interestingly, the same formula is valid
   here as well*" — i.e. Eq. (28)–(29) **is** TM-106524's exact stationary-shock
   numerical sound speed, carried into AUSM⁺-up unchanged. That is Liou's own
   statement about his own earlier report, which is the strongest cross-check
   available from the sources present.
2. **The derivation is re-done from scratch here and checked numerically**, so
   the claim does not rest on the quotation. With `H_t` continuous across a
   stationary shock, `a*_L = a*_R = a*`; the Prandtl relation `u_L u_R = a*²`
   then gives `â_L = a*²/u_L = u_R` (upstream supersonic) and `â_R = a*` (since
   `u_R < a*`), so `a_½ = u_R`, hence `M_R = 1` exactly. At `M_R = 1`,
   `M⁻_(4) = 0` and `P⁻_(5) = 0`; `M̄² = (M_L² + 1)/2 ≥ 1` kills `M_p`; and
   `P⁻_(5) = 0` kills `p_u`. The flux collapses to
   `(ρ_L u_L, ρ_L u_L² + p_L, ρ_L u_L H_L)` — the Rankine–Hugoniot flux, to
   round-off. Measured: arm 1 reports `a_½ = 7.500000000000e-01` exactly equal
   to `u_R = 0.75`, and `err_max = 2.37e-16`.
3. The `(α, β) = (3/16, 1/8)` selection argument and the [M1]–[M6]/[P1]–[P6]
   properties, which TM-106524 is already cited for in
   [`crates/cfd_riemann/src/ausm.rs`](../../crates/cfd_riemann/src/ausm.rs),
   are untouched by this work and their unit tests are unchanged and green.

**Recorded as an unfinished check**, with a FOLLOWUP: when TM-106524 is in the
drop, §2.3's own statement of the formula should be diffed against the above.
Nothing in this benchmark depends on that diff — every coefficient used here is
read from Liou 2006 — but the goal asked for it and it is only partly done.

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
| `out/json/*.json` | one record per case, written by the case itself — the committed evidence |
| `out/csv/*.csv` | arms 1 and 2 profiles, numerical **and exact**, per case |
| `out/log/*` | per-case stdout, `mac-run` driver logs, and the `mac-run` build attempt |
| `plots/*.png` | regenerated by `sweep.py --plot` from `out/json` + `out/csv` alone |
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
<!-- filled by the production sweep -->
<!-- RESULTS:END -->
