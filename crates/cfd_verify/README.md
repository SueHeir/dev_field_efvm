# `cfd_verify` — did the gate pass, and may it say so?

The CFD tier's **verification result sink**. A gate feeds it rows; it prints
them, writes one `gate,case,metric,value,band,status` CSV, and returns the
single boolean the binary turns into an exit code.

```text
Results::new(gate)
  .expect_cases(&[...])               -> Self   declare the case matrix up front
  .check  (case, metric, value, band) -> bool   gated:   value <= band
  .note   (case, metric, value)                 ungated: status DIAGNOSTIC, can never FAIL
  .require(case, metric, ok, detail)  -> bool   gated, no band: a non-vacuity precondition
  .verdict()                          -> bool   checks > 0 && failed == 0 && every declared case gated
  .finish(out)                        -> bool   writes <out>/<gate>.csv, prints the summary
```

## Why it exists

It was three near-duplicate methods at the top of
`examples/bench_verification/main.rs`, and the three of them together are the
mechanism that stops a diagnostic from quietly becoming an ungrounded gate —
and stops a gate from reporting PASS on no data at all. That mechanism is worth
more than the 90 lines it costs, and it was living in a binary where the only
way to exercise it was to run a 1000-step CFD simulation. A verdict-maker that
cannot be tested is a verdict-maker nobody tests.

Nothing here depends on a mesh, a solver, MPI or an `App`, which is the same
choice `cfd_diag` made for its locators and for the same reason: the rules are
unit-tested directly, on the pathological inputs a real run almost never
produces.

| source | what was harvested | now |
|---|---|---|
| `examples/bench_verification/main.rs` | `struct Results` with `check` / `note` / `require` / `finish`, the CSV header and the `{:.17e}` row format | [`Results`] |
| this crate's own `Weakness` section, 2026-12-05 | "nor one that omits a case entirely" — recorded and then built | [`Results::expect_cases`] |

## The three row kinds, and why there are three

| method | band | can FAIL | for |
|---|---|---|---|
| `check` | yes | yes | a quantity with a **pre-derived** pass band |
| `note` | no | **no** | a number worth recording that is *not* a conservation statement — wall momentum impulse, refinement-face counts, final time |
| `require` | no | yes | a **non-vacuity precondition**: "this run really did straddle a refinement jump" |

`note` is the escape hatch that keeps `check` honest: a diagnostic with no
derived band must not be gated, but it must still be recorded, or the next
person re-derives it from scratch. In `bench_verification` it carries the
slip-wall momentum drift, which is a real, large, *physically correct* number —
the walls exert a pressure impulse — and gating it would have meant inventing a
band for a quantity that is not conserved.

`require` is the escape hatch that keeps `check` **sharp**. Almost every
verification identity in this repo is satisfied perfectly by a run that did
nothing: a uniform state conserves exactly, an unrefined mesh has no refinement
jump to get wrong, a single-rank run has no cross-rank seam to mis-exchange. A
`require` row has no band because there is no tolerance to state — the
precondition either held or the measurement beside it is worthless. This is not
hypothetical: `bench_verification`'s `dynamics_nonvacuous` row exists because an
earlier version of that file put its pressure blob *outside* the box, and the
conservation gate passed, perfectly, on a quiescent uniform field.

## The vacuity rule

`verdict()` starts at `checks > 0 && failed == 0`. The first clause is
load-bearing: a gate that emitted only `note` rows has measured nothing, and
"nothing failed" is not the same claim as "something passed". Without it, a gate
whose `check`/`require` calls were all skipped — an early `return`, a `cfg` that
compiled them out, a loop over an empty case list — would print `0/0 checks
passed -> PASS` and exit 0.

## The declared-case rule

`checks > 0` is a floor, not a coverage check, and the gap between the two was
this crate's stated weakness for one day. It is the one way a gate here could
still print PASS while proving much less than it claimed: a gate whose
scheme-by-BC-by-resolution matrix **silently lost half its cases** — a build
that skipped a feature, a case that `return`ed early, a loop whose bound came
from a config that changed — leaves every surviving row passing, so the sink
prints PASS over a plausible-looking CSV with half the rows missing. Nobody
counts rows in a CSV.

`expect_cases` closes it. A gate names its cases at construction; `finish`
enforces the declaration **both ways**:

| condition | row | why |
|---|---|---|
| a declared case produced no **gated** row | `<case>,case_missing` FAIL, case named in the `case` column; `value` = how many rows of *any* kind it did produce | the case is gone, or stopped at its diagnostics |
| a case produced rows and was **never declared** | `<case>,case_undeclared` FAIL; `value` = how many rows | a renamed or mistyped case would otherwise read as one quiet gap plus one quiet addition, and only one of those is loud |
| coverage complete | one `(declared-cases),declared_cases_present` PASS row; `value` = the declared count | a coverage check that leaves no trace when it passes is the same unprovable claim this crate exists to refuse |

A **declared** case needs a *gated* row, not merely a row: a case that got as far
as its `note`s and then returned before its `check` is exactly the early exit
this is for, and the `value` column (`0` rows vs `2` rows) tells "never ran" from
"ran and stopped". An **undeclared** case is flagged on any row at all,
including a `note` — a gate that writes rows under a case name should be willing
to name it.

`verdict()` carries the same clauses as `finish`, so the two can never disagree;
`finish` adds the rows, it does not decide anything `verdict` would not.

**Declaring nothing is byte-identical to the old behaviour**: no coverage row,
no coverage clause in the verdict, same CSV. So adopting this is per-gate and
opt-in, and no existing caller changed meaning when it landed.

The declaration is deliberately a **literal list**, not something generated from
the loop that walks the matrix. A declaration derived from the same source as
the loop cannot catch that source shrinking, which is the failure being guarded
against. The cost is that the two lists must be kept in agreement by hand; the
gate FAILs loudly, naming the case, the moment they drift apart.

### Which gates declare their cases

As of 2026-12-05, in `dev_field_efvm`:

| gate | declares | cases |
|---|---|---|
| `bench_verification freestream-uniform` | **yes** | 6, literal `FREESTREAM_UNIFORM_CASES` |
| `bench_verification conservation` | **yes** | 6, literal `CONSERVATION_CASES` |
| `bench_verification conservation-control` | **yes** | 1 |
| `bench_verification freestream-amr` | **yes** (rank 0 only, which is the only rank that records rows) | 5, literal `FREESTREAM_AMR_CASES`, including the gate-level `all-cases` row |
| `bench_verification vortex-ranks` | **yes, but weakly** | 1, and its name *is* the rank count, so it cannot catch a lost case — there is only ever one. It catches a mislabelled one |
| `p4est_multirank` | **yes** | 3, literal `CASES` |
| `restart_determinism` | **yes** | 2, literal `CASES` |

Every other gate in the repo that reports through `Results` — and every gate
that does not use `Results` at all — still declares nothing, so its coverage is
exactly as unproven as it was before. That is the remaining exposure, and it is
listed rather than implied: a gate absent from the table above has no
declared-case protection.

## What stays with the caller

* **Bands.** A band is a claim about a particular discretisation and belongs
  next to the gate that derives it, not in generic machinery. `cfd_verify` never
  invents, widens or defaults a band.
* **MPI reductions.** The sink is rank-agnostic. `bench_verification` reduces
  across ranks and builds its `Results` on rank 0 only.
* **Per-rank-count file naming.** `finish` writes `<gate>.csv`; the caller
  renames it to `<gate>_np<N>.csv` so one rank count cannot clobber another.

## Weakness

The sink still does not know what a gate *meant* to measure, so it cannot catch
a gate that records **the wrong quantity under the right name**. `expect_cases`
closed the "omits a case entirely" half of the old weakness and left this half
untouched: a gate that declares `hllc/periodic` and dutifully reports a `check`
row called `max_rel_drift` under it, computed from the wrong array, passes every
rule here.

Three narrower limits worth stating:

* **The declaration is only as good as the list.** A case deleted from *both*
  the loop and the declaration in one edit is invisible — this catches drift
  between the two, not a deliberate shrink. The literal list at least makes the
  shrink appear in the diff.
* **A gate with no declaration is unprotected**, and most gates in the repo have
  none. The table above is the inventory; nothing enforces that a gate joins it.
* **`checks > 0` is still the only floor for an undeclared gate**: one `require`
  row and nothing else is, as far as this crate can tell, a gate.

What it does guarantee is that a row with no band cannot silently acquire one,
that a precondition that came back empty is a FAIL, that `0/0` is never a PASS,
and — for a gate that declares — that a case which stopped reporting is a FAIL
that names itself.
