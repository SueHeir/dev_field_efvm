# Fixture: a shared validation document with NOTHING wrong with it

Negative-control input for `ci/assert-no-duplicate-rows.py`. Every shape in
here is legitimate repetition, and the checker must stay silent about all of
it. If a future tightening of the rule makes this file an error, the rule is
wrong: these patterns are all in the real `README.md` and `VALIDATION.md`.

## Validations

| case | evidence tier | mode | result |
|---|---|---|---|
| [bench_alpha](bench_alpha/README.md) | analytical | full | PASS — 3 of 3 |
| [bench_beta](bench_beta/README.md) | analytical | smoke | PASS — 7 of 7 |
| `crates/x/tests/gamma.rs` | analytical | smoke | PASS |

## Verifications

The same benchmark may hold one row here and one above: they are two different
gates that happen to live in one binary, which is why the rule is scoped to a
single table rather than to the file.

| case | what it pins | mode | result |
|---|---|---|---|
| [bench_alpha](bench_alpha/README.md) | rank-count invariance | full | PASS |

## A table that is not a case table

Its first column repeats by design, and the checker must not look at it: the
real `README.md` has two `origin/main` rows and two `cost of ...` rows.

| checkout | HEAD | note |
|---|---|---|
| `origin/main` of FIELD | `aaaaaaa` | git URL |
| `origin/main` of this repo | `bbbbbbb` | git URL |
| `origin/main` of GRASS | `ccccccc` | git URL |

## A case row whose label was re-worded

Keyed on the link target, so this is the same case as the row above it only if
the target matches — here it does not, and that is not an error.

| case | reference | mode |
|---|---|---|
| [`bench_delta`, 4 cases](examples/bench_delta/) | exact | full |
| [`bench_epsilon`](examples/bench_epsilon/) | exact | full |
