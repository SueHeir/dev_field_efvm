# The TM-106524 cross-check, completed

This goal asked for the Eq. (28)/(30) derivation to be cross-checked against

> M.-S. Liou, *A Continuing Search for a Near-Perfect Numerical Flux Scheme.
> Part I: AUSM⁺*, **NASA TM-106524**, NASA Lewis Research Center, Cleveland OH,
> **March 1994**, 47 p. (report also carries `N94-25180`.)

§2.3's exact stationary-shock numerical speed of sound. An earlier run of this
goal recorded the check as **unfinished**, because TM-106524 is not in the
2026-12-05 NAS literature drop (`grep -ril 106524 nas_txt/` matches only Liou
2006's own reference list, entry [16]) and that agent had no network.

It is finished now. The report was retrieved from **NTRS**, NASA's own public
repository, which is a primary source for a NASA TM:

```text
citation : https://ntrs.nasa.gov/citations/19940020698
pdf      : https://ntrs.nasa.gov/api/citations/19940020698/downloads/19940020698.pdf
retrieved: 2026-12-05
bytes    : 1957838   (48 pages)
sha256   : e287f6b896b01d786e178f5818dadb92e34da5c76d7eed9e19f0e3752dac77a1
```

The PDF is **not committed here** — it is a 1.9 MB third-party document and this
repo is not a literature store. The URL and the SHA-256 above are enough to
re-fetch and verify the exact bytes these quotations were read from. A FOLLOWUP
proposes adding it to the fleet literature drop, where it belongs.

The scan is old and its extracted text is lossy, so every quotation below is
given **as extracted** and then read, with the reading marked as such. Nothing
in this file is taken from `benchmarks.csv`.

---

## 1. What TM-106524 §2.3 actually says

The section is **§2.3, "Definition of `a_{j+1/2}`"** (p. 13–15) — the section
number the goal names. It opens by stating the problem Liou 2006 Eq. (69) later
leaves open:

> Recall that we still have one yet unattended task: namely selecting an
> interface speed of sound `a_{j+1/2}` in order to achieve the unified formula
> for both the U- and M-splittings. … it is obvious we can no longer use each
> respective speed of sound, `a_j` or `a_{j+1}`, but instead should use a common
> one: `a_{j+1/2} = a(U_j, U_{j+1})`. (24)
>
> … It is this freedom that allows us to make a favorable choice to attain an
> exact capture of a single stationary shock.

### Lemma 2.6 and Eq. (25) — the exact stationary-shock sound speed

Extracted verbatim:

```text
LemIna 2.6: Consider a stationary shock problem:
UL, x < xj,U = UR, x > xj,
where the normal shock relation is connected by UL and Un and uj > aj. Let a_ be the
critical speed of sound evaluated at Uj(= UL), then
aj+l/2 --a;2/uj                                                            (25)
exactly captures the shock without any intermediate states.
```

Read: **Lemma 2.6.** For a stationary shock with `U_L` upstream and `u_j > a*_j`,
with `a*` the critical speed of sound evaluated at `U_j (= U_L)`,

```text
a_{j+1/2} = a*² / u_j                                                      (25)
```

"exactly captures the shock without any intermediate states."

The proof's own intermediate result, extracted:

```text
a_l/2 = U R = U i.
```

read `a_{1/2} = u_R = u_i` — i.e. the interface sound speed **equals the
post-shock velocity**, which is the statement arm 1 of this benchmark measures
directly (`a_½ = 7.500000000000e-01 = u₂`, flux error `0`).

And the closing step, extracted:

```text
URu L = a*L2 = a*R2 - 2 a_
7+1
where at is the speed of sound based on the total enthalpy hr.
```

read: the **Prandtl relation** `u_R u_L = a*_L² = a*_R² = [2/(γ+1)] a_t²`, with
`a_t` "the speed of sound based on the total enthalpy `h_t`". Since
`a_t² = (γ−1) h_t`, that is

```text
a*² = [2(γ − 1)/(γ + 1)] h_t
```

which is **Liou 2006 Eq. (29) exactly**.

### Eq. (27) — the generalisation to all speed regimes

Extracted:

```text
Note that the formula (25) is valid for UL > a*L. For a flow covering different speed
regimes, we extend the definition to:
                                                                      a*)  (27)
aj+l/2 = min(aL, aR), a ----a'rain(l, [u I .
That is, _ is taken to be a* when lu] < a*.
```

Read:

```text
a_{j+1/2} = min(â_L, â_R),    â = a* · min(1, a*/|u|)                      (27)
```

"That is, `â` is taken to be `a*` when `|u| < a*`."

---

## 2. The cross-check itself

**TM-106524 Eq. (27) and Liou 2006 Eq. (28) are the same formula.** Liou 2006
writes

```text
a_½ = min(â_L, â_R),   â = a*²/max(a*, |u|)                      Liou 2006 (28)
```

and TM-106524 writes `â = a* · min(1, a*/|u|)`. These are algebraically
identical:

```text
a* · min(1, a*/|u|) = min(a*, a*²/|u|) = a*² / max(a*, |u|)
```

(the last step divides `a*²` by the larger of `a*` and `|u|`). Both branches
agree with the prose on each side: TM-106524's "`â` is taken to be `a*` when
`|u| < a*`" is exactly Liou 2006's `â = a*²/a* = a*` in the subsonic branch, and
in the supersonic branch both reduce to `â = a*²/|u|`, which is Eq. (25).

So Liou 2006 §2.3.1's claim about his own earlier report —

> "Similar to the AUSM⁺ scheme [16], it is also possible for the basic scheme to
> find an interface speed of sound `a_½` such that a normal shock can be exactly
> resolved … *Interestingly, the same formula is valid here as well*"

— **checks out against the report itself**, not merely against his assertion of
it. That is the cross-check this goal asked for, and it passes.

The numerical confirmation is already in the gate: on arm 1's derived
Rankine–Hugoniot states (`γ = 1.4`, `M₁ = 2`, `a₁ = 1`), `a*² = 1.5` and
`u_L = 2`, so TM-106524 Eq. (25) predicts `a_½ = 1.5/2 = 0.75`, and
`InterfaceSoundSpeed::ExactShock` — coded from Liou 2006 Eq. (28), independently
of this document — measures `a_½ = 7.500000000000e-01`. The unit test
`eq28_matches_tm106524_eq25_on_the_stationary_shock` asserts that identity over
`M₁ ∈ {1.5, 2, 3, 6, 12}`.

## 3. Two things TM-106524 adds that strengthen this benchmark's findings

Neither was available to the earlier run, and both are *primary-source
corroboration of results arms 1 and 2 had already measured*.

### 3.1 The arithmetic mean is named, and named as losing the exact property

Extracted:

```text
Remark: Other formulas can be also used for simplicity, but at the expense of losing the
above exact property. We have tested the following obvious alternatives:
                     1
aj+l/2 -" -_(aj ÷ a/+l),
aj+l/2 : a_+l,
aj+ l /2 : rnin( aj , a j+l).
Despite some expected minor differences among their solutions, no other adverse effects
have been discovered thus fax in our tests.
```

Read: the alternatives Liou tested were `a_{j+1/2} = ½(a_j + a_{j+1})`,
`a_{j+1/2} = a_{j+1}`, and `a_{j+1/2} = min(a_j, a_{j+1})`, offered "for
simplicity, but **at the expense of losing the above exact property**".

The first of those is precisely the arithmetic mean this repo was using, and
"losing the exact property" is precisely what arm 1 measures: `err_max`
`2.372992e-01` for the mean against `2.368476e-16` for Eqs. (28)/(30), at every
resolution. The benchmark and the 1994 report agree, and the report says it
first.

Note also the hedge in the same remark — "no other adverse effects have been
discovered thus far in our tests". Arm 3 of this benchmark is a case where an
adverse effect *is* discovered: Eq. (28) makes Quirk's duct `Dmax` **worse** than
the mean, by a factor of 1.4253. That is not a contradiction of the report (the
duct is not among its tests) but it is a counterexample to the hedge, and it is
the measured result this benchmark exists to record.

### 3.2 The entropy violation is stated in 1994, not first in 2006

Extracted:

```text
Remark: Due to the above exact property, the AUSM +, like the Roe splitting, also can
not distinguish whether the discontinuity is a shock or an expansion. However, it must be
noted that except in this rather isolated situation, the AUSM + does not behave like the
Roe scheme in other cases ... More specifically, the AUSM +, based on our numerical
experiences, does not appear to branch into an entropy-violating solution if the initial
condition is not exactly the expansion-jump condition.
```

This is Liou 2006 §2.3.2's premise — exactness implies inability to tell a
compression shock from an expansion shock — already stated in 1994, together
with the caveat that it needs the initial condition to be *exactly* the
expansion-jump condition. Arm 2 of this benchmark sets exactly that condition on
purpose, which is why Eq. (28) holds `jump_max = 1.000000e+00` there and why
that FAIL is the verification rather than a defect. TM-106524 has no Eq. (30):
the flow-direction sign flip is new in the 2006 paper, which is consistent with
§2.3.2 presenting it as a fresh "slight modification".

---

## 4. What this cross-check does *not* settle

* It confirms the **sound-speed formula** and `a*`. It says nothing about the
  `M_p` / `p_u` low-Mach terms of AUSM⁺-up, which do not exist in TM-106524 —
  Liou 2006 §2.3.1's "even when both `M_p` and `p_u` are included" is the claim
  that the formula *survives* their addition, and that part rests on the 2006
  paper plus this benchmark's arm 1, not on the 1994 report.
* TM-106524 is 1-D throughout, so it does **not** resolve the `H_t` vs `H_n`
  reading of Eq. (29) under direction splitting (README §1, weakness 3). Its
  Prandtl-relation proof does, however, *support* the normal-frame choice: the
  relation it invokes is a statement about normal components, which is the
  argument this implementation already gives.
* The `(α, β) = (3/16, 1/8)` selection and the [M1]–[M6]/[P1]–[P6] splitting
  properties are cited to TM-106524 elsewhere in `ausm.rs` and are untouched by
  this work.
