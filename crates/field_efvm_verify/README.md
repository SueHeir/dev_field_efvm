# `field_efvm_verify` — did the gate pass, and may it say so?

The CFD tier's **verification result sink**. A gate feeds it rows; it prints
them, writes one `gate,case,metric,value,band,status` CSV, and returns the
single boolean the binary turns into an exit code.

```text
Results::new(gate)
  .check  (case, metric, value, band) -> bool   gated:   value <= band
  .note   (case, metric, value)                 ungated: status DIAGNOSTIC, can never FAIL
  .require(case, metric, ok, detail)  -> bool   gated, no band: a non-vacuity precondition
  .verdict()                          -> bool   checks > 0 && failed == 0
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
choice `field_efvm_diag` made for its locators and for the same reason: the rules are
unit-tested directly, on the pathological inputs a real run almost never
produces.

| source | what was harvested | now |
|---|---|---|
| `examples/bench_verification/main.rs` | `struct Results` with `check` / `note` / `require` / `finish`, the CSV header and the `{:.17e}` row format | [`Results`] |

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

`verdict()` is `checks > 0 && failed == 0`. The first clause is load-bearing:
a gate that emitted only `note` rows has measured nothing, and "nothing failed"
is not the same claim as "something passed". Without it, a gate whose
`check`/`require` calls were all skipped — an early `return`, a `cfg` that
compiled them out, a loop over an empty case list — would print `0/0 checks
passed -> PASS` and exit 0.

## What stays with the caller

* **Bands.** A band is a claim about a particular discretisation and belongs
  next to the gate that derives it, not in generic machinery. `field_efvm_verify` never
  invents, widens or defaults a band.
* **MPI reductions.** The sink is rank-agnostic. `bench_verification` reduces
  across ranks and builds its `Results` on rank 0 only.
* **Per-rank-count file naming.** `finish` writes `<gate>.csv`; the caller
  renames it to `<gate>_np<N>.csv` so one rank count cannot clobber another.

## Weakness

The sink does not know what a gate *meant* to measure, so it cannot catch a
gate that records the wrong quantity under the right name, nor one that omits a
case entirely. `checks > 0` is the floor, not a coverage check: a gate with one
`require` row and nothing else is, as far as this crate can tell, a gate. What
it does guarantee is that a row with no band cannot silently acquire one, that a
precondition that came back empty is a FAIL, and that `0/0` is never a PASS.
